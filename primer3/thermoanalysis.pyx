# cython: language_level=3
# Copyright (C) 2014-2026. Ben Pruitt & Nick Conway; Wyss Institute
# Copyright (C) 2023-2026 Ben Pruitt & Nick Conway;
# See LICENSE for full GPLv2 license.
#
# This program is free software; you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation; either version 2 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along
# with this program; if not, write to the Free Software Foundation, Inc.,
# 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
'''
primer3.thermoanalysis
~~~~~~~~~~~~~~~~~~~~~~

Contains Cython functions and classes that enable repeated thermodynamic
calculations using common calculation parameters.

The parameters included in this module map to the `ntthal` binary
(`thal.c/h` source) in the `primer3` library and ARE NOT covered in the
primer design documentation provided with `primer3`. Please see class and
method docstrings in `primer3-py` for parameter explanations.

Calculations are performed under the following paradigm:

1) Instantiate :class:`ThermoAnalysis` object with appropriate parameters

.. code-block:: python

    oligo_calc = ThermoAnalysis(mv_conc=50, dv_conc=0.2)

2) Use the object instance for subsequent calculations

.. code-block:: python

    for primer in primer_list:
        print(oligo_calc.calc_tm(primer))  # Print the melting temp


3) (optional) You can update an individual parameter at any time

.. code-block:: python

    oligo_calc.mv_conc = 80  # Increase the monovalent ion conc to 80 mM

'''
from cython cimport typeof
from libc.stdlib cimport free
from libc.string cimport memcpy

import atexit
import re
import threading
import warnings as pywarnings
from typing import (
    Any,
    Optional,
    Union,
)

import primer3.p3helpers as p3h
from primer3 import argdefaults

cimport primer3.p3helpers as p3h

# This lock is required for thread safety for 1.0.0 major release.
# The goal is remove this requirement in related changes in v1.1.x+ minor
# release

DEFAULT_P3_ARGS = argdefaults.Primer3PyArguments()
SNAKE_CASE_DEPRECATED_MSG = 'Function deprecated please use "%s" instead'

include 'thermoanalysis.pxi'

# The offset and size of a field: compared for the shadow struct in
# thermoanalysis.pxd and the struct of thal.h
cdef inline tuple _field(void* struct_ptr, void* field_ptr, size_t size):
    '''
    Args:
        struct_ptr: pointer to a struct
        field_ptr: pointer to a field of that struct
        size: size of the field

    Returns:
        offset and size of the field

    '''
    return (<char*> field_ptr - <char*> struct_ptr, size)


cdef bint _shadow_struct_matches():
    '''
    Compares the shadow struct `p3_thal_args_t` with `thal_args` of Primer3's
    `thal.h`

    Returns:
        True if both have the same size and every field the same offset and
        size

    '''
    cdef thal_args a
    cdef p3_thal_args_t sa
    if sizeof(p3_thal_args_t) != sizeof(thal_args):
        return False
    return [
        _field(&a, &a.type, sizeof(a.type)),
        _field(&a, &a.maxLoop, sizeof(a.maxLoop)),
        _field(&a, &a.mv, sizeof(a.mv)),
        _field(&a, &a.dv, sizeof(a.dv)),
        _field(&a, &a.dntp, sizeof(a.dntp)),
        _field(&a, &a.dna_conc, sizeof(a.dna_conc)),
        _field(&a, &a.temp, sizeof(a.temp)),
        _field(&a, &a.dimer, sizeof(a.dimer)),
        _field(&a, &a.dmso_conc, sizeof(a.dmso_conc)),
        _field(&a, &a.dmso_fact, sizeof(a.dmso_fact)),
        _field(&a, &a.formamide_conc, sizeof(a.formamide_conc)),
    ] == [
        _field(&sa, &sa.type, sizeof(sa.type)),
        _field(&sa, &sa.maxLoop, sizeof(sa.maxLoop)),
        _field(&sa, &sa.mv, sizeof(sa.mv)),
        _field(&sa, &sa.dv, sizeof(sa.dv)),
        _field(&sa, &sa.dntp, sizeof(sa.dntp)),
        _field(&sa, &sa.dna_conc, sizeof(sa.dna_conc)),
        _field(&sa, &sa.temp, sizeof(sa.temp)),
        _field(&sa, &sa.dimer, sizeof(sa.dimer)),
        _field(&sa, &sa.dmso_conc, sizeof(sa.dmso_conc)),
        _field(&sa, &sa.dmso_fact, sizeof(sa.dmso_fact)),
        _field(&sa, &sa.formamide_conc, sizeof(sa.formamide_conc)),
    ]


# The shadow struct in thermoanalysis.pxd must match the library's struct
# field by field: Cython uses its own declaration
if not _shadow_struct_matches():
    raise ImportError('thermoanalysis.pxd does not match the Primer3 thal.h')

Str_Bytes_T = Union[str, bytes]


def get_dunder_file() -> str:
    return __file__


# ~~~~~~~~~~~~~~~~~~~~~~~~~ External C declarations ~~~~~~~~~~~~~~~~~~~~~~~~~ #


# ~~~~~~~~~~~~~~~ Utility functions to enforce utf8 encoding ~~~~~~~~~~~~~~~ #

cdef inline bytes _bytes(s):
    if isinstance(s, str):
        return s.encode('utf8')
    elif isinstance(s, bytes):
        return s
    else:
        try:
            return str(s).encode('utf8')
        except Exception:
            raise TypeError(f'Expected str or bytes, got {type(s)}')


def _thal_structures_cleanup():
    destroy_thal_structures()


atexit.register(_thal_structures_cleanup)


def precision(x, pts=None):
    return x if pts is None else round(x, pts)


# ~~~~~~~~~~~~~~ Thermodynamic calculations class declarations ~~~~~~~~~~~~~~ #


def _unescape_drawing(drawing: str) -> str:
    '''
    Primer3 returns the drawing of a structure escaped to fit into one line of
    Boulder-IO output

    Args:
        drawing: drawing with line breaks as ``\\n``, box-drawing characters as
            for example ``U+2510`` and degree signs as ``&deg;``

    Returns:
        the drawing as plain text with several lines

    '''
    drawing = re.sub(
        r'U\+([0-9A-Fa-f]{4})',
        lambda match: chr(int(match[1], 16)),
        drawing,
    )
    return drawing.replace('\\n', '\n').replace('&deg;', '\N{DEGREE SIGN}')


cdef class ThermoResult:
    ''' Class that wraps the ``thal_results`` struct from libprimer3
    to expose tm, dg, dh, and ds values that result from a :meth:`calc_hairpin`,
    :meth:`calc_homodimer`, :meth:`calc_heterodimer`, or
    :meth:`calc_end_stability` calculation.

    '''

    def __cinit__(self):
        self.thalres.msg[0] = 0
        self.thalres.temp = 0.0
        self.thalres.ds = self.thalres.dh = self.thalres.dg = 0.0
        self.thalres.align_end_1 = self.thalres.align_end_2 = 0

    @property
    def structure_found(self) -> bool:
        ''' Whether or not a structure (hairpin, dimer, etc) was found as a
        result of the calculation.
        '''
        # Without a structure, Primer3 sets all values to 0
        return not (
            self.thalres.temp == 0.0 and
            self.thalres.ds == 0.0 and
            self.thalres.dh == 0.0
        )

    @property
    def tm(self) -> float:
        ''' Melting temperature of the structure in deg. C '''
        return self.thalres.temp

    @property
    def ds(self) -> float:
        ''' delta S (entropy) of the structure (cal/K*mol) '''
        return self.thalres.ds

    @property
    def dh(self) -> float:
        ''' delta H (enthalpy) of the structure (cal/mol) '''
        return self.thalres.dh

    @property
    def dg(self) -> float:
        ''' delta G (Gibbs free energy) of the structure (cal/mol) '''
        return self.thalres.dg

    @property
    def ascii_structure_lines(self):
        ''' Drawing of the structure split into individual lines. The first
        line holds the calculated values, e.g.::

            [
                'Tm: 17.8\N{DEGREE SIGN}C  dG: -4487 cal/mol  ...',
                "5' AGTTTAACAAATTATCTCGATCGGTTG 3'",
                '                    ||||||',
                "             3' GTTGGCTAGCTCTATTAAACAATTTGA 5'",
            ]

        '''
        if self.ascii_structure:
            return self.ascii_structure.strip('\n').split('\n')
        else:
            return None

    def check_exc(self) -> ThermoResult:
        ''' Check the ``.msg`` attribute of the internal thalres struct and
        raise a :class:`RuntimeError` exception if it is not an empty string.
        Otherwise, return a reference to the current object.

        Raises:
            :class:`RuntimeError`: Message of internal C error

        '''
        if len(self.thalres.msg):
            raise RuntimeError(self.thalres.msg.decode('utf8', 'replace'))
        else:
            return self

    def __repr__(self) -> str:
        ''' Human-readable representation of the object '''
        return (
            f'ThermoResult(structure_found={self.structure_found}, '
            f'tm={self.tm:0.2f}, dg={self.dg:0.2f}, '
            f'dh={self.dh:0.2f}, ds={self.ds:0.2f})'
        )

    def __str__(self) -> str:
        ''' Wraps ``__repr`` '''
        return self.__repr__()

    def todict(self, pts=None) -> dict[str, Any]:
        '''
        Args:
            pts: precision to round floats to

        Returns:
            dictionary form of the :class:`ThermoResult`

        '''
        return {
            'structure_found': self.structure_found,
            'ascii_structure': self.ascii_structure,
            'tm': precision(self.tm, pts),
            'dg': precision(self.dg, pts),
            'dh': precision(self.dh, pts),
            'ds': precision(self.ds, pts)
        }


def _conditional_get_enum_int(
        arg_name: str,
        arg_value: Union[str, int],
        dict_obj: dict[str, int],
) -> int:
    '''Helper function to conditionally resolve an argument value enum value
    using either key or to just return the key if it is an integer

    Args:
        arg_name: Name of argument resolving
        arg_value: integer value or string name key mapping to an integer
        dict_obj: dictionary mapping the string to an int

    Returns:
        integer value for the key in the map

    Raises:
        :class:`ValueError`: arg_value missing in the map ``dict_obj``
        :class:`TypeError`: invalid type for the key

    '''
    if isinstance(arg_value, int):
        if arg_value in dict_obj.values():
            return arg_value
        raise ValueError(
            f'{arg_value} is not a valid integer value for {arg_name}, '
            f'must be one of {sorted(dict_obj.values())}',
        )
    elif isinstance(arg_value, str):
        if arg_value in dict_obj:
            return dict_obj[arg_value]
        raise ValueError(
            f'{arg_name}: {arg_value} argument not in {dict_obj}',
        )
    raise TypeError(
        f'{arg_name}: {arg_value} argument must be a string or integer',
    )


# The longest sequence that `oligotm` accepts, see MAX_PRIMER_LENGTH in
# Primer3's oligotm.c
_MAX_NN_LENGTH = 36


cdef class _ThermoAnalysis:
    ''' Python class that serves as the entry point for thermodynamic
    calculations. Should be instantiated with the proper thermodynamic
    parameters for seqsequence calculations (salt concentrations, correction
    methods, limits, etc.). See module docstring for more information.
    '''

    tm_methods_dict = {
        'breslauer': 0,
        'santalucia': 1,
        'santalucia_2004': 2,
    }

    salt_correction_methods_dict = {
        'schildkraut': 0,
        'santalucia': 1,
        'owczarzy': 2
    }
    # NOTE: Unused but here as a reference
    thal_alignment_types_dict = {
        'thal_alignment_any': 1,
        'thal_alignment_end1': 2,
        'thal_alignment_end2': 3,
        'thal_alignment_hairpin': 4,
    }

    def __cinit__(
                self,
                mv_conc: float = DEFAULT_P3_ARGS.mv_conc,
                dv_conc: float = DEFAULT_P3_ARGS.dv_conc,
                dntp_conc: float = DEFAULT_P3_ARGS.dntp_conc,
                dna_conc: float = DEFAULT_P3_ARGS.dna_conc,
                dmso_conc: float = DEFAULT_P3_ARGS.dmso_conc,
                dmso_fact: float = DEFAULT_P3_ARGS.dmso_fact,
                formamide_conc: float = DEFAULT_P3_ARGS.formamide_conc,
                annealing_temp_c: float = DEFAULT_P3_ARGS.annealing_temp_c,
                temp_c: float = DEFAULT_P3_ARGS.temp_c,
                max_loop: int = DEFAULT_P3_ARGS.max_loop,
                temp_only: int = DEFAULT_P3_ARGS.temp_only,
                debug: int = 0,
                max_nn_length: int = DEFAULT_P3_ARGS.max_nn_length,
                tm_method: Union[int, str] = DEFAULT_P3_ARGS.tm_method,
                salt_correction_method: Union[int, str] = \
                    DEFAULT_P3_ARGS.salt_corrections_method,
        ):
        '''
        NOTE: this class uses properties to enable multi type value assignment
        as a convenience to enable string keys to set the integer values of
        struct fields required in the `thalargs` fields
        Args:
            thal_type: type of thermodynamic alignment, a string name key or
                integer value member of the thal_alignment_types_dict dict::
                    {
                        'thal_alignment_any': 1,
                        'thal_alignment_end1': 2,
                        'thal_alignment_end2': 3,
                        'thal_alignment_hairpin': 4,
                    }
                these values are typically set internal to specific calculation
                methods in `primer3-py`::
                    thal_alignment_any -> calc_heterodimer, calc_homodimer
                    thal_alignment_end1 -> calc_end_stability (3')
                    thal_alignment_end2 -> [unused] (5')
                    thal_alignment_hairpin -> calc_hairpin
            mv_conc: concentration of monovalent cations (mM)
            dv_conc: concentration of divalent cations (mM)
            dntp_conc: concentration of dNTP-s (mM)
            dna_conc: concentration of oligonucleotides (mM)
            dmso_conc: Concentration of DMSO (%)
            dmso_fact: DMSO correction factor, default 0.6
            formamide_conc: Concentration of formamide (mol/l)
            annealing_temp_c: Actual annealing temperature of the PCR reaction
                in (C)
            temp_c: temperature from which hairpin structures will be
                calculated (C)
            max_loop: maximum size of loop size of bases to consider in calcs
            temp_only: print only temp to stderr
            debug: if non zero, print debugging info to stderr
            max_nn_length: The maximum sequence length for using the nearest
                neighbor model (as implemented in oligotm), at most 36.  For
                sequences longer than this, `seqtm` uses the "GC%" formula
                implemented in long_seq_tm.  Use only when calling the
                :meth:`_ThermoAnalysis.calc_tm` method
            tm_method: Type of temperature method, a string name key or integer
                value member of the ``tm_methods_dict dict``::
                {
                    'breslauer': 0,
                    'santalucia': 1,
                    'santalucia_2004': 2
                }
            salt_correction_method: Type of salt correction method, a string
                name key or integer value member of the
                ``salt_correction_methods_dict``::
                {
                    'schildkraut': 0,
                    'santalucia': 1,
                    'owczarzy': 2
                }

            '''
        self.thalargs.mv = mv_conc
        self.thalargs.dv = dv_conc
        self.thalargs.dntp = dntp_conc
        self.thalargs.dna_conc = dna_conc
        self.thalargs.temp = temp_c + 273.15  # Convert to Kelvin
        self.thalargs.maxLoop = max_loop
        if temp_only:
            if debug:
                self.eval_mode = thal_mode.THL_DEBUG_F
            else:
                self.eval_mode = thal_mode.THL_FAST
        else:
            # NOTE: THL_GENERAL prints the results, as `ntthal` does. All modes
            # calculate the same values.
            if debug:
                self.eval_mode = thal_mode.THL_DEBUG
            else:
                self.eval_mode = thal_mode.THL_FAST

        # self.thalargs.temponly = temp_only
        # self.thalargs.debug = debug

        self.max_nn_length = max_nn_length

        self.tm_method = tm_method
        self.salt_correction_method = salt_correction_method

        # Create reverse maps for properties
        self._tm_methods_int_dict = {
            v: k
            for k, v in self.tm_methods_dict.items()
        }
        self._salt_correction_methods_int_dict = {
            v: k
            for k, v in self.salt_correction_methods_dict.items()
        }

        self.dmso_conc = dmso_conc
        self.dmso_fact = dmso_fact
        self.formamide_conc = formamide_conc
        self.annealing_temp_c = annealing_temp_c

    # ~~~~~~~~~~~~~~~~~~~~~~ Property getters / setters ~~~~~~~~~~~~~~~~~~~~~ #
    @property
    def mv_conc(self) -> float:
        ''' Concentration of monovalent cations (mM) '''
        return self.thalargs.mv

    @mv_conc.setter
    def mv_conc(self, value: float):
        self.thalargs.mv = value

    @property
    def dv_conc(self) -> float:
        ''' Concentration of divalent cations (mM) '''
        return self.thalargs.dv

    @dv_conc.setter
    def dv_conc(self, value: float):
        self.thalargs.dv = value

    @property
    def dntp_conc(self) -> float:
        ''' Concentration of dNTPs (mM) '''
        return self.thalargs.dntp

    @dntp_conc.setter
    def dntp_conc(self, value: float):
        self.thalargs.dntp = value

    @property
    def dna_conc(self) -> float:
        ''' Concentration of DNA oligos (nM) '''
        return self.thalargs.dna_conc

    @dna_conc.setter
    def dna_conc(self, value: float):
            self.thalargs.dna_conc = value

    @property
    def temp_c(self) -> float:
        ''' Simulation temperature (deg. C) '''
        return self.thalargs.temp - 273.15

    @temp_c.setter
    def temp_c(self, value: Union[int, float]):
        ''' Store in degrees Kelvin '''
        self.thalargs.temp = value + 273.15

    @property
    def max_loop(self) -> int:
        ''' Maximum hairpin loop size (bp) '''  # TODO: Is bp correct here?
        return self.thalargs.maxLoop

    @max_loop.setter
    def max_loop(self, value: int):
        if 0 <= value < 31:
            self.thalargs.maxLoop = value
        else:
            raise ValueError(f'max_loop must be less than 31, received {value}')

    @property
    def max_nn_length(self) -> int:
        ''' Maximum sequence length for the nearest-neighbor model. Primer3
        supports at most 36 bases.
        '''
        return self._max_nn_length

    @max_nn_length.setter
    def max_nn_length(self, value: int):
        if value > _MAX_NN_LENGTH:
            raise ValueError(
                f'max_nn_length must be at most {_MAX_NN_LENGTH}, '
                f'received {value}'
            )
        self._max_nn_length = value

    @property
    def tm_method(self) -> str:
        '''Method used to calculate melting temperatures. May be provided as
        a string (see :attr:`tm_methods_dict`) or the respective integer
        representation.

        '''
        return self._tm_methods_int_dict[self._tm_method]

    @tm_method.setter
    def tm_method(self, value: Union[int, str]):
        self._tm_method = _conditional_get_enum_int(
            'tm_method',
            value,
            _ThermoAnalysis.tm_methods_dict,
        )

    @property
    def salt_correction_method(self) -> str:
        ''' Method used for salt corrections applied to melting temperature
        calculations. May be provided as a string (see
        :attr:`salt_correction_methods_dict`) or the respective integer
        representation.

        '''
        return self._salt_correction_methods_int_dict[self._salt_correction_method]

    @salt_correction_method.setter
    def salt_correction_method(self, value: Union[int, str]):
        self._salt_correction_method = _conditional_get_enum_int(
            'salt_correction_method',
            value,
            _ThermoAnalysis.salt_correction_methods_dict,
        )

    def set_thermo_args(
            self,
            mv_conc: Union[float, int] = DEFAULT_P3_ARGS.mv_conc,
            dv_conc: Union[float, int] = DEFAULT_P3_ARGS.dv_conc,
            dntp_conc: Union[float, int] = DEFAULT_P3_ARGS.dntp_conc,
            dna_conc: Union[float, int] = DEFAULT_P3_ARGS.dna_conc,
            dmso_conc: float = DEFAULT_P3_ARGS.dmso_conc,
            dmso_fact: float = DEFAULT_P3_ARGS.dmso_fact,
            formamide_conc: float = DEFAULT_P3_ARGS.formamide_conc,
            annealing_temp_c: float = DEFAULT_P3_ARGS.annealing_temp_c,
            temp_c: Union[float, int] = DEFAULT_P3_ARGS.temp_c,
            max_nn_length: int = DEFAULT_P3_ARGS.max_nn_length,
            max_loop: int = DEFAULT_P3_ARGS.max_loop,
            tm_method: str = DEFAULT_P3_ARGS.tm_method,
            salt_corrections_method: str = DEFAULT_P3_ARGS.salt_corrections_method,
            **kwargs,
    ):
        '''
        Set parameters in global :class:`_ThermoAnalysis` instance

        Args:
            mv_conc: Monovalent cation conc. (mM)
            dv_conc: Divalent cation conc. (mM)
            dntp_conc: dNTP conc. (mM)
            dna_conc: DNA conc. (nM)
            dmso_conc: Concentration of DMSO (%)
            dmso_fact: DMSO correction factor, default 0.6
            formamide_conc: Concentration of formamide (mol/l)
            annealing_temp_c: Actual annealing temperature of the PCR reaction
                in (C)
            temp_c: Simulation temperature for dG (Celsius)
            max_nn_length: Maximum length for nearest-neighbor calcs, at
                most 36
            tm_method: Tm calculation method (breslauer, santalucia or
                santalucia_2004)
            salt_corrections_method: Salt correction method (schildkraut, owczarzy,
                santalucia)

        '''
        self.mv_conc = float(mv_conc)
        self.dv_conc = float(dv_conc)
        self.dntp_conc = float(dntp_conc)
        self.dna_conc = float(dna_conc)

        self.dmso_conc = float(dmso_conc)
        self.dmso_fact = float(dmso_fact)
        self.formamide_conc = float(formamide_conc)
        self.annealing_temp_c = float(annealing_temp_c)

        self.temp_c = float(temp_c)
        self.max_loop = int(max_loop)
        self.tm_method = tm_method
        self.salt_correction_method = salt_corrections_method

        self.max_nn_length = int(max_nn_length)

    # ~~~~~~~~~~~~~~ Thermodynamic calculation instance methods ~~~~~~~~~~~~~ #

    cdef inline ThermoResult _run_thal(
            _ThermoAnalysis self,
            unsigned char *s1,
            unsigned char *s2,
            int alignment_type,
            bint output_structure,
    ):
        '''
        Run one thermodynamic alignment

        Args:
            s1: sequence string 1
            s2: sequence string 2
            alignment_type: member of `thal_alignment_type`
            output_structure: If True, build output structure.

        Returns:
            Computed result

        '''
        cdef:
            ThermoResult tr_obj = ThermoResult()
            # Copied, because other threads can change `self` while the GIL is
            # released
            p3_thal_args_t targs = self.thalargs
            thal_results res
            int emode = self.eval_mode

        targs.type = alignment_type
        targs.dimer = 0 if alignment_type == thal_alignment_type.thal_hairpin else 1
        targs.dmso_conc = self.dmso_conc
        targs.dmso_fact = self.dmso_fact
        targs.formamide_conc = self.formamide_conc
        if output_structure:
            emode = thal_mode.THL_STRUCT

        with nogil:
            thal(
                <const unsigned char*> s1,
                <const unsigned char*> s2,
                <const thal_args*> &targs,
                <const thal_mode> emode,
                &res,
            )
        memcpy(tr_obj.thalres.msg, res.msg, sizeof(res.msg))
        tr_obj.thalres.temp = res.temp
        tr_obj.thalres.dg = res.dg
        tr_obj.thalres.ds = res.ds
        tr_obj.thalres.dh = res.dh
        tr_obj.thalres.align_end_1 = res.align_end_1
        tr_obj.thalres.align_end_2 = res.align_end_2
        # `sec_struct` is allocated by thal() and NULL without a structure
        try:
            if output_structure:
                tr_obj.ascii_structure = ''
                if res.sec_struct != NULL:
                    tr_obj.ascii_structure = _unescape_drawing(
                        res.sec_struct.decode('utf8'),
                    )
        finally:
            free(res.sec_struct)
        return tr_obj

    cdef inline ThermoResult calc_heterodimer_c(
            _ThermoAnalysis self,
            unsigned char *s1,
            unsigned char *s2,
            bint output_structure,
    ):
        '''
        C only heterodimer computation

        Args:
            s1: sequence string 1
            s2: sequence string 2
            output_structure: If True, build output structure.

        Returns:
            Computed heterodimer result

        '''
        return self._run_thal(
            s1,
            s2,
            thal_alignment_type.thal_any,
            output_structure,
        )

    cpdef ThermoResult calc_heterodimer(
            _ThermoAnalysis self,
            object seq1,
            object seq2,
            bint output_structure = False,
    ):
        ''' Calculate the heterodimer formation thermodynamics of two DNA
        sequences, ``seq1`` and ``seq2``

        Args:
            seq1: (str | bytes) sequence string 1
            seq2: (str | bytes) sequence string 2
            output_structure: If True, build output structure.

        Returns:
            Computed heterodimer ``ThermoResult``

        '''
        # first convert any unicode to a byte string and then
        # cooerce to a unsigned char * see:
        # http://docs.cython.org/src/tutorial/strings.html#encoding-text-to-bytes
        py_s1 = <bytes> _bytes(seq1)
        cdef unsigned char* s1 = py_s1
        py_s2 = <bytes> _bytes(seq2)
        cdef unsigned char* s2 = py_s2

        tr_obj = _ThermoAnalysis.calc_heterodimer_c(
            <_ThermoAnalysis> self,
            s1,
            s2,
            output_structure,
        )
        return tr_obj

    cpdef tuple mispriming_check(
            _ThermoAnalysis self,
            object putative_seq,
            object sequences,
            double tm_threshold,
    ):
        '''
        Calculate the heterodimer formation thermodynamics of a DNA
        sequence, ``putative_seq`` with a list of sequences relative to
        a melting temperature threshold

        Args:
            putative_seq: (str | bytes) sequence to check
            sequences: (Iterable[str | bytes]) Iterable of sequence strings to
                check against
            tm_threshold: melting temperature threshold

        Returns:
            tuple[bool, int, float] of form::
                is_offtarget (bool),
                max_offtarget_seq_idx (int),
                max_offtarget_tm (double)

        '''
        cdef:
            bint is_offtarget = False
            Py_ssize_t i
            double max_offtarget_tm = 0
            double offtarget_tm
            unsigned char* s2
            Py_ssize_t max_offtarget_seq_idx = -1

            bytes py_s2
            bytes py_s1 = <bytes> _bytes(putative_seq)
            unsigned char* s1 = py_s1

        for i, seq in enumerate(sequences):
            py_s2 = <bytes> _bytes(seq)
            s2 = py_s2
            offtarget_tm = _ThermoAnalysis.calc_heterodimer_c(
                <_ThermoAnalysis> self,
                s1,
                s2,
                0,
            ).tm
            if offtarget_tm > max_offtarget_tm:
                max_offtarget_seq_idx = i
                max_offtarget_tm = offtarget_tm
            if offtarget_tm > tm_threshold:
                is_offtarget = True
                break
        return is_offtarget, max_offtarget_seq_idx, max_offtarget_tm

    cdef inline ThermoResult calc_homodimer_c(
            _ThermoAnalysis self,
            unsigned char *s1,
            bint output_structure,
    ):
        '''
        C only homodimer computation

        Args:
            s1: sequence string 1
            output_structure: If True, build output structure.

        Returns:
            Computed homodimer ``ThermoResult``

        '''
        return self._run_thal(
            s1,
            s1,
            thal_alignment_type.thal_any,
            output_structure,
        )

    cpdef ThermoResult calc_homodimer(
            _ThermoAnalysis self,
            object seq1,
            bint output_structure = False,
    ):
        ''' Calculate the homodimer formation thermodynamics of a DNA
        sequence, ``seq1``

        Args:
            seq1: (str | bytes) sequence string 1
            output_structure: If True, build output structure.

        Returns:
            Computed homodimer ``ThermoResult``

        '''
        # first convert any unicode to a byte string and then
        # cooerce to a unsigned char *
        py_s1 = <bytes> _bytes(seq1)
        cdef unsigned char* s1 = py_s1

        return _ThermoAnalysis.calc_homodimer_c(
            <_ThermoAnalysis> self,
            s1,
            output_structure,
        )

    cdef inline ThermoResult calc_hairpin_c(
            _ThermoAnalysis self,
            unsigned char *s1,
            bint output_structure,
    ):
        '''
        C only hairpin computation

        Args:
            s1: sequence string 1
            output_structure: If True, build output structure.

        Returns:
            Computed hairpin ``ThermoResult``

        '''
        return self._run_thal(
            s1,
            s1,
            thal_alignment_type.thal_hairpin,
            output_structure,
        )

    cpdef ThermoResult calc_hairpin(
            _ThermoAnalysis self,
            object seq1,
            bint output_structure = False,
    ):
        ''' Calculate the hairpin formation thermodynamics of a DNA
        sequence, ``seq1``

        Args:
            seq1: (str | bytes) sequence string 1
            output_structure: If True, build output structure.

        Returns:
            Computed hairpin ``ThermoResult``

        '''
        # first convert any unicode to a byte string and then
        # cooerce to a unsigned char *
        py_s1 = <bytes> _bytes(seq1)
        cdef unsigned char* s1 = py_s1

        tr_obj =  _ThermoAnalysis.calc_hairpin_c(
            <_ThermoAnalysis> self,
            s1,
            output_structure,
        )
        return tr_obj


    cdef inline ThermoResult calc_end_stability_c(
            _ThermoAnalysis self,
            unsigned char *s1,
            unsigned char *s2,
    ):
        '''
        C only end stability computation

        Args:
            s1: sequence string 1
            s2: sequence string 2

        Returns:
            Computed end stability ``ThermoResult``

        '''
        return self._run_thal(
            s1,
            s2,
            thal_alignment_type.thal_end1,
            False,
        )

    def calc_end_stability(
            _ThermoAnalysis self,
            object seq1,
            object seq2,
    ) -> ThermoResult:
        ''' Calculate the 3' end stability of DNA sequence `seq1` against DNA
        sequence `seq2`

        Args:
            seq1: sequence string 1
            seq2: sequence string 2

        Returns:
            Computed end stability ``ThermoResult``

        '''
        # first convert any unicode to a byte string and then
        # cooerce to a unsigned char * see:
        # http://docs.cython.org/src/tutorial/strings.html#encoding-text-to-bytes
        py_s1 = <bytes> _bytes(seq1)
        cdef unsigned char* s1 = py_s1
        py_s2 = <bytes> _bytes(seq2)
        cdef unsigned char* s2 = py_s2

        tr_obj = _ThermoAnalysis.calc_end_stability_c(
                <_ThermoAnalysis> self,
                s1,
                s2,
            )
        return tr_obj


    cdef inline double calc_tm_c(
            _ThermoAnalysis self,
            char *s1,
    ):
        '''
        C only Tm computation

        Args:
            s1: sequence string 1

        Returns:
            floating point Tm result
        '''
        cdef:
            p3_thal_args_t targs = self.thalargs
            double dmso_conc = self.dmso_conc
            double dmso_fact = self.dmso_fact
            double formamide_conc = self.formamide_conc
            int max_nn_length = self._max_nn_length
            int tmmeth = self._tm_method
            int salt_correction_method = self._salt_correction_method
            double annealing_temp_c = self.annealing_temp_c
            tm_ret tm_val

        with nogil:
            tm_val = seqtm(
                <const char*> s1,
                targs.dna_conc,
                targs.mv,
                targs.dv,
                targs.dntp,
                dmso_conc,
                dmso_fact,
                formamide_conc,
                max_nn_length,
                <tm_method_type> tmmeth,
                <salt_correction_type> salt_correction_method,
                annealing_temp_c,
            )
        return tm_val.Tm

    def calc_tm(
            _ThermoAnalysis self,
            object seq1,
    ) -> float:
        '''Calculate the melting temperature (Tm) of a DNA sequence (deg. C).

        Args:
            seq1: (str | bytes) sequence string 1

        Returns:
            floating point Tm result

        Raises:
            ValueError: If sequence contains non-ACGT bases
        '''

        # Validate and convert to uppercase if needed
        if isinstance(seq1, bytes):
            seq1 = p3h.ensure_acgt_uppercase_b(seq1)
        else:
            # Path for strings AND custom objects
            # If it is a custom object (not a string), convert it now.
            if not isinstance(seq1, str):
                try:
                    seq1 = str(seq1)
                except Exception:
                    raise TypeError(f"Expected str, bytes or string-convertible object, got {type(seq1)}")

            # Now safely call the string validator
            seq1 = p3h.ensure_acgt_uppercase(seq1)

        # Convert to bytes and call C function
        py_s1 = <bytes> _bytes(seq1)
        cdef char* s1 = py_s1

        return _ThermoAnalysis.calc_tm_c(<_ThermoAnalysis> self, s1)

    def todict(self) -> dict[str, Any]:
        '''
        Returns:
            dictionary form of the :class:`_ThermoAnalysis` instance

        '''
        return {
            'mv_conc':      self.mv_conc,
            'dv_conc':      self.dv_conc,
            'dntp_conc':    self.dntp_conc,
            'dna_conc':     self.dna_conc,
            'temp_c':       self.temp_c,
            'max_loop':     self.max_loop,
            # 'temp_only':    self.temp_only,
            # 'debug':        self.thalargs.debug,
            'max_nn_length': self.max_nn_length,
            'tm_method':    self.tm_method,
            'salt_correction_method': self.salt_correction_method
        }

    def run_design(
            self,
            global_args: dict[str, Any],
            seq_args: Optional[dict[str, Any]],
            misprime_lib: Optional[dict[str, Any]] = None,
            mishyb_lib: Optional[dict[str, Any]] = None,
    ) -> dict[str, Any]:
        '''Wraps the primer design functionality of Primer3.

        .. versionadded:: 2.0.0
            list versions of `PRIMER_{PAIR, LEFT, RIGHT, INTERNAL}` are added
            to the design output dictionary keys as a convenience.
            Original per item `PRIMER_` keys are retained as well for
            compatibility.

        Args:
            seq_args: Primer3 sequence/design args as per Primer3 docs
            global_args: Primer3 global args as per Primer3 docs
            misprime_lib: `Sequence name: sequence` dictionary for mispriming
                checks.
            mishyb_lib: `Sequence name: sequence` dictionary for
                mishybridization checks.

        Returns:
            primer3 key value results dictionary
        '''
        # A new dict: the caller's global_args must not get the sequence tags
        args = {**global_args, **seq_args} if seq_args else {}
        if not args:
            raise ValueError(
                'seq_args must be a non-empty dict '
                '(a primer design requires at least a SEQUENCE_TEMPLATE)'
            )
        # The parameter tables and the path of the k-mer lists belong to the
        # process, so a design that uses them must run alone
        loads_parameters = bool(args.get('PRIMER_THERMODYNAMIC_PARAMETERS_PATH'))
        masks_template = f"{args.get('PRIMER_MASK_TEMPLATE', '')}" not in ('', '0')
        if loads_parameters or masks_template:
            # Designs in other threads wait for the lock of the condition
            with _DESIGNS_CHANGED:
                _DESIGNS_CHANGED.wait_for(lambda: not _RUNNING_DESIGNS)
                try:
                    return _run_design(args, misprime_lib, mishyb_lib)
                finally:
                    # Otherwise all later calculations would use the tables of
                    # this design. Not safe while other threads run
                    # calculations with the `calc_*` methods.
                    if loads_parameters:
                        thal_restore_default_values()
        design = object()
        with _DESIGNS_CHANGED:
            _RUNNING_DESIGNS.add(design)
        try:
            return _run_design(args, misprime_lib, mishyb_lib)
        finally:
            with _DESIGNS_CHANGED:
                _RUNNING_DESIGNS.remove(design)
                _DESIGNS_CHANGED.notify_all()


# The designs that run at the moment in all threads, see `run_design`
_RUNNING_DESIGNS: set = set()
_DESIGNS_CHANGED = threading.Condition()

# These arguments are not passed to Primer3: with P3_FILE_FLAG it would write
# files to the working directory
_IGNORED_TAGS = frozenset(['P3_FILE_FLAG'])


def _design_tags(
        args: dict[str, Any],
        misprime_lib: Optional[dict[str, Any]],
        mishyb_lib: Optional[dict[str, Any]],
) -> list[tuple[bytes, bytes]]:
    '''
    Args:
        args: Primer3 global and sequence args
        misprime_lib: library that replaces the file in
            PRIMER_MISPRIMING_LIBRARY
        mishyb_lib: library that replaces the file in
            PRIMER_INTERNAL_MISHYB_LIBRARY

    Returns:
        tags and values to set in the Primer3 record

    Raises:
        ValueError: a value cannot be converted

    '''
    ignored = set(_IGNORED_TAGS)
    if misprime_lib:
        ignored.add('PRIMER_MISPRIMING_LIBRARY')
    if mishyb_lib:
        ignored.add('PRIMER_INTERNAL_MISHYB_LIBRARY')
    if not args.get('PRIMER_THERMODYNAMIC_PARAMETERS_PATH'):
        # An empty path resets the tables, which other threads may be using.
        # They are the built-in tables already.
        ignored.add('PRIMER_THERMODYNAMIC_PARAMETERS_PATH')
    # Primer3 keeps the path of an earlier design; an empty value resets it
    args = {'PRIMER_MASK_KMERLIST_PATH': '', **args}
    return [
        (_bytes(tag), _bytes(value))
        for tag, value in argdefaults.boulder_items(args)
        if tag not in ignored
    ]


cdef object _add_library(
        p3_record_state* rec,
        const char* tag,
        object seq_dict,
        const pr_append_str* error,
):
    '''
    Adds a library of sequences for mispriming checks to the record

    Args:
        rec: Primer3 record
        tag: PRIMER_MISPRIMING_LIBRARY or PRIMER_INTERNAL_MISHYB_LIBRARY
        seq_dict: Sequence dictionary in the format <seq name: sequence>
        error: message of the record's errors

    Raises:
        OSError: a name or sequence has the wrong type or is not valid
        MemoryError: Primer3 ran out of memory

    '''
    cdef int status = p3_init_library(rec, tag)
    for name, seq in seq_dict.items():
        if status != P3_EXIT_OK:
            break
        if not isinstance(name, (str, bytes)) or not isinstance(
            seq, (str, bytes),
        ):
            raise OSError(
                'Error creating mispriming/mishybridization library: names '
                'and sequences must be str or bytes'
            )
        name_b = _bytes(name)
        seq_b = _bytes(seq)
        status = p3_add_library_sequence(rec, tag, name_b, seq_b)
    if status == P3_EXIT_OUT_OF_MEMORY:
        raise MemoryError('Primer3 ran out of memory')
    if status != P3_EXIT_OK:
        message = ''
        if error.data != NULL:
            message = error.data.decode('utf8', 'replace')
        raise OSError(
            f'Error creating mispriming/mishybridization library: {message}'
        )


def _run_design(
        args: dict[str, Any],
        misprime_lib: Optional[dict[str, Any]],
        mishyb_lib: Optional[dict[str, Any]],
) -> dict[str, Any]:
    '''Implementation of :meth:`_ThermoAnalysis.run_design`

    Args:
        args: Primer3 global and sequence args
        misprime_lib: `Sequence name: sequence` dictionary for mispriming
            checks.
        mishyb_lib: `Sequence name: sequence` dictionary for
            mishybridization checks.

    Returns:
        primer3 key value results dictionary

    Raises:
        ValueError: an argument is not valid
        OSError: Primer3 reports another error
        RuntimeError: Primer3 reports an error in its own code
        MemoryError: Primer3 ran out of memory

    '''
    cdef:
        p3_global_settings* pa = NULL
        seq_args_t* sa = NULL
        p3_record_state* rec = NULL
        p3retval* retval = NULL
        pr_append_str fatal_err
        pr_append_str nonfatal_err

    tags = _design_tags(args, misprime_lib, mishyb_lib)

    init_pr_append_str(&fatal_err)
    init_pr_append_str(&nonfatal_err)
    try:
        pa = p3_create_global_settings()
        sa = create_seq_arg()
        if pa != NULL and sa != NULL:
            rec = p3_begin_record(pa, sa, &fatal_err, &nonfatal_err)
        if rec == NULL:
            raise MemoryError('Primer3 ran out of memory')
        if misprime_lib:
            _add_library(
                rec, b'PRIMER_MISPRIMING_LIBRARY', misprime_lib, &fatal_err,
            )
        if mishyb_lib:
            _add_library(
                rec, b'PRIMER_INTERNAL_MISHYB_LIBRARY', mishyb_lib, &fatal_err,
            )
        for tag, value in tags:
            # As in primer3_core, unknown tags are ignored. Errors are in the
            # result of p3_run_record(), as is a lack of memory.
            p3_set_tag(rec, tag, value)
        with nogil:
            retval = p3_run_record(rec)
        if retval == NULL:
            raise MemoryError('Primer3 ran out of memory')
        return _design_output_to_dict(pa, sa, retval)
    finally:
        destroy_p3retval(retval)
        p3_destroy_record(rec)
        destroy_seq_args(sa)
        p3_destroy_global_settings(pa)
        destroy_pr_append_str_data(&fatal_err)
        destroy_pr_append_str_data(&nonfatal_err)
        destroy_dpal_thal_arg_holder()


cdef class _DesignOutput:
    '''Collects the output of one design

    Attributes:
        tags: values of the Primer3 output tags
        oligos: for each kind of oligo, such as ``PRIMER_LEFT``, a list with
            one dictionary per returned oligo
        exc: exception raised in a callback, which cannot pass through the C
            code

    '''
    cdef:
        dict tags
        dict oligos
        object exc

    def __cinit__(self):
        self.tags = {}
        self.oligos = {
            f'PRIMER_{kind}': [] for kind in ('PAIR', 'LEFT', 'RIGHT', 'INTERNAL')
        }
        self.exc = None


cdef int _store(
        void* context,
        const char* group,
        int number,
        const char* field,
        object value,
) noexcept:
    '''
    Adds one output tag, such as ``PRIMER_LEFT_0_TM``, to the output

    Args:
        context: _DesignOutput
        group: first part of the tag, such as ``PRIMER_LEFT``
        number: number of the oligo, or P3_NO_NUMBER
        field: last part of the tag, empty for the position of the oligo
        value: value of the tag

    Returns:
        0 to continue the output, 1 to stop it

    '''
    output = <_DesignOutput> context
    try:
        tag = group.decode('utf8')
        if number != P3_NO_NUMBER:
            name = field.decode('utf8')
            oligos = output.oligos[tag]
            while len(oligos) <= number:
                oligos.append({})
            oligos[number][name or 'COORDS'] = value
            tag = f'{tag}_{number}_{name}' if name else f'{tag}_{number}'
        output.tags[tag] = value
    except BaseException as exc:
        output.exc = exc
        return 1
    return 0


# The callbacks of `p3_output_tags`, one for each type of value
cdef int _store_text(
        void* context, const char* group, int number, const char* field,
        const char* text,
) noexcept:
    return _store(context, group, number, field, text.decode('utf8', 'replace'))


cdef int _store_integer(
        void* context, const char* group, int number, const char* field,
        int value,
) noexcept:
    return _store(context, group, number, field, value)


cdef int _store_number(
        void* context, const char* group, int number, const char* field,
        double value,
) noexcept:
    return _store(context, group, number, field, value)


cdef int _store_position(
        void* context, const char* group, int number, const char* field,
        int start, int length,
) noexcept:
    return _store(context, group, number, field, [start, length])


cdef int _store_library_hit(
        void* context, const char* group, int number, const char* field,
        double score, const char* name,
) noexcept:
    return _store(
        context, group, number, field, (score, name.decode('utf8', 'replace')),
    )


cdef dict _design_output_to_dict(
        const p3_global_settings* pa,
        const seq_args_t* sa,
        const p3retval* retval,
):
    '''
    Args:
        pa: primer3 global settings
        sa: primer3 sequence args
        retval: primer3 design result

    Returns:
        converted Python dictionary of design output created from the ``retval``
        data

    Raises:
        see :func:`_run_design`

    '''
    cdef:
        int status
        p3_output_functions functions
        _DesignOutput output = _DesignOutput()

    functions.text = _store_text
    functions.integer = _store_integer
    functions.number = _store_number
    functions.position = _store_position
    functions.library_hit = _store_library_hit

    status = p3_output_tags(pa, sa, retval, &functions, <void*> output)
    if output.exc is not None:
        raise output.exc
    if status == P3_EXIT_OUT_OF_MEMORY:
        raise MemoryError('Primer3 ran out of memory')
    if 'PRIMER_ERROR' in output.tags:
        error = output.tags['PRIMER_ERROR']
        if p3_get_rv_error_code(retval) == P3_EXIT_PROGRAM_ERROR:
            raise RuntimeError(error)
        # `tag_error`: Primer3 found the error before the design
        raise ValueError(error) if retval.tag_error else OSError(error)
    if status != P3_EXIT_OK:
        raise RuntimeError(f'Primer3 output failed with status {status}')
    output.tags.update(output.oligos)
    return output.tags


class Singleton(type):
    _instances = {}  # type: ignore

    def __call__(cls, *args, **kwargs):
        if cls not in cls._instances:
            cls._instances[cls] = super(Singleton, cls).__call__(
                *args,
                **kwargs,
            )
        return cls._instances[cls]


class ThermoAnalysis(_ThermoAnalysis):
    '''
    Subclass of :class:`_ThermoAnalysis` to enable singleton behavior

    As of v1.2.0 no longer a :class:`Singleton` as thread-safety exists
    '''

    def calcHeterodimer(
        self,
        seq1: Str_Bytes_T,
        seq2: Str_Bytes_T,
        output_structure: bool = False,
    ) -> ThermoResult:
        '''
        .. deprecated:: 1.0.0. Choose :meth:`calc_heterodimer` instead
        Calculate the heterodimer formation thermodynamics of two DNA
        sequences, ``seq1`` and ``seq2``

        Args:
            seq1: (str | bytes) sequence string 1
            seq2: (str | bytes) sequence string 2
            output_structure: If :const:`True`, build output structure.

        Returns:
            Computed heterodimer :class`ThermoResult`

        '''
        pywarnings.warn(SNAKE_CASE_DEPRECATED_MSG % 'calc_heterodimer')
        return self.calc_heterodimer(seq1, seq2, output_structure)

    def calcHomodimer(
        self,
        seq1: Str_Bytes_T,
        output_structure: bool = False,
    ) -> ThermoResult:
        '''.. deprecated:: 1.0.0. Choose :meth:`calc_homodimer` instead
        Calculate the homodimer formation thermodynamics of a DNA
        sequence, ``seq1``

        Args:
            seq1: (str | bytes) sequence string 1
            output_structure: If :const:`True`, build output structure.

        Returns:
            Computed homodimer :class:`ThermoResult`

        '''
        pywarnings.warn(SNAKE_CASE_DEPRECATED_MSG % 'calc_homodimer')
        return self.calc_homodimer(seq1, output_structure)

    def calcHairpin(
        self,
        seq1: Str_Bytes_T,
        output_structure: bool = False,
    ) -> ThermoResult:
        '''.. deprecated:: 1.0.0. Choose :meth:`calc_hairpin` instead
        Calculate the hairpin formation thermodynamics of a DNA
        sequence, ``seq1``

        Args:
            seq1: (str | bytes) sequence string 1
            output_structure: If :const:`True`, build output structure.

        Returns:
            Computed hairpin :class:`ThermoResult`

        '''
        pywarnings.warn(SNAKE_CASE_DEPRECATED_MSG % 'calc_hairpin')
        return self.calc_hairpin(seq1, output_structure)

    def calcEndStability(
        self,
        seq1: Str_Bytes_T,
        seq2: Str_Bytes_T,
    ) -> ThermoResult:
        '''
        .. deprecated:: 1.0.0. Choose :meth:`calc_end_stability` instead
        Calculate the 3' end stability of DNA sequence ``seq1`` against DNA
        sequence ``seq2``

        Args:
            seq1: sequence string 1
            seq2: sequence string 2

        Returns:
            Computed end stability :class`ThermoResult`

        '''
        pywarnings.warn(SNAKE_CASE_DEPRECATED_MSG % 'calc_end_stability')
        return self.calc_end_stability(seq1, seq2)

    def calcTm(
        self,
        seq1: Str_Bytes_T,
    ) -> float:
        '''
        .. deprecated:: 1.0.0. Choose :meth:`calc_tm` instead
        Calculate the melting temperature (Tm) of a DNA sequence (deg. C).

        Args:
            seq1: (str | bytes) sequence string 1

        Returns:
            floating point Tm result

        Raises:
            ValueError: If sequence contains non-ACGT bases
        '''
        pywarnings.warn(SNAKE_CASE_DEPRECATED_MSG % 'calc_tm')
        return self.calc_tm(seq1)

def get_libprimer3_version() -> str:
    '''Get the version of the underlying libprimer3 C library.

    Returns:
        str: The version string of libprimer3
    '''
    return libprimer3_release().decode('utf-8')
