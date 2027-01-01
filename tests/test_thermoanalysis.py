# Copyright (C) 2014-2026. Ben Pruitt & Nick Conway; Wyss Institute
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
tests.test_thermoanalysis
~~~~~~~~~~~~~~~~~~~~~~~~~

Unit tests for the primer3-py low level thermodynamic calculation bindings.

'''

from __future__ import print_function

import math
import random
import re
import unittest
from typing import (
    Any,
    Optional,
)

from primer3 import (  # type: ignore
    bindings,
    p3helpers,
    thermoanalysis,
)

from . import (
    _leakcheck,
    wrappers,
)


def _owczarzy_eq16_tm(
        tm_1m_c: float,
        seq: str,
        mv_mm: float,
        dv_mm: float,
        dntp_mm: float,
) -> float:
    '''Independent implementation of the Owczarzy et al. (2008) divalent
    cation correction (Eqs. 16 and 18-20), applied to the 1 M Na+ Tm.

    Only valid in the regime where Eq. 16 applies (no monovalent cations, or
    sqrt([Mg2+]) / [Mon+] >= 0.22).
    '''
    n = len(seq)
    fgc = sum(c in 'GC' for c in seq.upper()) / n
    mg = (dv_mm - dntp_mm) / 1000.0
    mon = mv_mm / 1000.0
    a, b, c, d = 3.92e-5, -9.11e-6, 6.26e-5, 1.42e-5
    e, f, g = -4.82e-4, 5.25e-4, 8.31e-5
    if mon > 0 and math.sqrt(mg) / mon < 6.0:
        ln_mon = math.log(mon)
        a = 3.92e-5 * (0.843 - 0.352 * math.sqrt(mon) * ln_mon)
        d = 1.42e-5 * (1.279 - 4.03e-3 * ln_mon - 8.03e-3 * ln_mon ** 2)
        g = 8.31e-5 * (0.486 - 0.258 * ln_mon + 5.25e-3 * ln_mon ** 3)
    ln_mg = math.log(mg)
    correction = (
        a + b * ln_mg + fgc * (c + d * ln_mg) +
        (1.0 / (2.0 * (n - 1))) * (e + f * ln_mg + g * ln_mg ** 2)
    )
    return 1.0 / (1.0 / (tm_1m_c + 273.15) + correction) - 273.15


class TestLowLevelBindings(unittest.TestCase):

    def setUp(self) -> None:
        '''Set up test case'''
        random.seed(42)  # Make random operations deterministic

    def rand_args(self) -> None:
        self.seq1 = ''.join([
            random.choice('ATGC') for _ in
            range(random.randint(20, 59))
        ])
        self.seq2 = ''.join([
            random.choice('ATGC') for _ in
            range(random.randint(20, 59))
        ])

        self.mv_conc = random.uniform(1, 200)
        self.dv_conc = random.uniform(0, 40)
        self.dntp_conc = random.uniform(0, 20)
        self.dna_conc = random.uniform(0, 200)
        self.temp_c = random.randint(10, 70)
        self.max_loop = random.randint(10, 30)
        self.dmso_conc = 0.0
        self.dmso_fact = random.uniform(0.5, 0.7)
        self.formamide_conc = random.uniform(0.8, 1.0)
        self.annealing_temp_c = -10.0  # see oligotm_main.c

        # NOTE: commented out but useful for figuring out bugs in code
        # if they exist
        # self.seq1 = 'GTGTCCAATCGACATTTAGGAGCTACGCGGCCAGGGGCAAA'
        # self.seq2 = 'TGCATTGAATGCGTGTCACGTTATGCACGC'

        # self.mv_conc = 1.1
        # self.dv_conc = 20.0
        # self.dntp_conc = 10.0
        # self.dna_conc = 20.0
        # self.temp_c = 50.0
        # self.max_loop = 20
        # self.dmso_conc = 0.0
        # self.dmso_fact= 0.6
        # self.formamide_conc = 0.0
        # self.annealing_temp_c = -10.0  # see oligotm_main.c
        # self.max_nn_length = 36

    def check_drawing(self, res, seq1: str, seq2: Optional[str]) -> None:
        '''Check the drawing of a structure: the values in the first line and,
        for dimers, the two strands around the base pairs
        '''
        lines = res.ascii_structure_lines
        self.assertTrue(
            lines[0].startswith(f'Tm: {res.tm:.1f}\N{DEGREE SIGN}C  dG: '),
        )
        self.assertNotIn('\\n', res.ascii_structure)
        self.assertNotIn('U+', res.ascii_structure)
        self.assertIn('|', res.ascii_structure)
        if seq2 is not None:
            self.assertEqual(len(lines), 4)
            self.assertEqual(
                re.sub('[^ACGT]', '', lines[1]), seq1,
            )
            self.assertEqual(
                re.sub('[^ACGT]', '', lines[3]), seq2[::-1],
            )

    def test_calc_tm(self) -> None:
        '''Test basic calc_tm input'''
        for _ in range(100):
            self.rand_args()
            # The limit of `oligotm`
            self.seq1 = self.seq1[:36]
            binding_tm = bindings.calc_tm(
                seq=self.seq1,
                mv_conc=self.mv_conc,
                dv_conc=self.dv_conc,
                dntp_conc=self.dntp_conc,
                dna_conc=self.dna_conc,
                dmso_conc=self.dmso_conc,
                dmso_fact=self.dmso_fact,
                formamide_conc=self.formamide_conc,
                annealing_temp_c=self.annealing_temp_c,
            )
            wrapper_tm = wrappers.calc_tm(
                seq=self.seq1,
                mv_conc=self.mv_conc,
                dv_conc=self.dv_conc,
                dntp_conc=self.dntp_conc,
                dna_conc=self.dna_conc,
                dmso_conc=self.dmso_conc,
                dmso_fact=self.dmso_fact,
                formamide_conc=self.formamide_conc,
                annealing_temp_c=self.annealing_temp_c,
            )
            self.assertAlmostEqual(binding_tm, wrapper_tm, delta=0.5)

    def test_calc_tm_short_sequences(self) -> None:
        '''Sequences shorter than 2 nt must return the OLIGOTM_ERROR sentinel
        rather than reading out of bounds (empty) or returning a nonsense Tm
        (1 nt).
        '''
        OLIGOTM_ERROR = -999999.9999
        for seq in ('', 'A', 'a', b'', b'C'):
            self.assertAlmostEqual(
                bindings.calc_tm(seq),
                OLIGOTM_ERROR,
                places=3,
            )
        # A 2-nt sequence is still computed normally (not the sentinel).
        self.assertGreater(bindings.calc_tm('AT'), OLIGOTM_ERROR)

    def test_tm_methods(self) -> None:
        '''santalucia_2004 (new in Primer3 3.0) is accepted by name and
        number; unknown numbers are rejected.
        '''
        seq = 'ACGTACGTACGTACGTAAACG'
        tms = {}
        for name, number in (
            ('breslauer', 0),
            ('santalucia', 1),
            ('santalucia_2004', 2),
        ):
            by_name = thermoanalysis.ThermoAnalysis(tm_method=name)
            by_number = thermoanalysis.ThermoAnalysis(tm_method=number)
            self.assertEqual(by_name.tm_method, name)
            self.assertEqual(by_number.tm_method, name)
            self.assertEqual(by_name.todict()['tm_method'], name)
            tms[name] = by_name.calc_tm(seq)
            self.assertEqual(by_number.calc_tm(seq), tms[name])
            self.assertGreater(tms[name], 0)
        self.assertEqual(len(set(tms.values())), 3)
        with self.assertRaises(ValueError):
            thermoanalysis.ThermoAnalysis(tm_method=3)
        with self.assertRaises(ValueError):
            thermoanalysis.ThermoAnalysis(salt_correction_method=7)

    def test_calc_tm_length_limit(self) -> None:
        '''The nearest-neighbor model must be used up to ``max_nn_length``,
        which can be at most 36 as in Primer3, and the GC formula above.
        '''
        seq = 'ACGTTGCAAC' * 7
        for length, expected in (
            (36, 74.5084),
            (37, 73.2973),  # GC formula
            (61, 78.7873),
        ):
            self.assertAlmostEqual(
                bindings.calc_tm(seq[:length]),
                expected,
                places=3,
                msg=length,
            )
        # A lower limit
        self.assertNotAlmostEqual(
            bindings.calc_tm(seq[:36], max_nn_length=35),
            bindings.calc_tm(seq[:36]),
            places=1,
        )
        with self.assertRaises(ValueError):
            bindings.calc_tm(seq[:20], max_nn_length=37)
        with self.assertRaises(ValueError):
            thermoanalysis.ThermoAnalysis(max_nn_length=60)

    def test_calc_tm_equals_duplex_tm(self) -> None:
        '''The documentation recommends the duplex with the reverse complement
        for the nearest-neighbor Tm of 37 to 60 bases. It must agree with
        `calc_tm` where both work, and with the values of primer3-py 2.4.0,
        whose `calc_tm` used the model up to 60 bases.
        '''
        rng = random.Random(189)
        ta = thermoanalysis.ThermoAnalysis(dmso_conc=5.0, formamide_conc=0.8)
        for length in range(15, 37):
            seq = ''.join(rng.choice('ACGT') for _ in range(length))
            duplex = ta.calc_heterodimer(seq, p3helpers.reverse_complement(seq))
            self.assertAlmostEqual(ta.calc_tm(seq), duplex.tm, places=6)
        for length, expected in ((37, 75.7228), (45, 78.2185), (60, 81.5530)):
            seq = ('ACGTTGCAAC' * 6)[:length]
            duplex = bindings.calc_heterodimer(
                seq, p3helpers.reverse_complement(seq),
            )
            self.assertAlmostEqual(duplex.tm, expected, places=3)

    def test_calc_tm_owczarzy_length_term(self) -> None:
        '''The length-dependent term of the Owczarzy et al. (2008) Eq. 16
        divalent cation correction must not be dropped by integer division.
        See issue #178.
        '''
        kw: dict[str, Any] = {
            'tm_method': 'santalucia',
            'salt_corrections_method': 'owczarzy',
        }
        # (seq, mv_conc, dv_conc, dntp_conc, dna_conc, expected Tm). The
        # expected values are Eq. 16 including the length term (they agree
        # with upstream primer3 >= c5b092b); the first is also within 0.5 C
        # of the measured value in Owczarzy et al. 2008, Table S1 (27.4 C).
        cases = (
            ('ATCAATCATA', 0.0, 3.0, 0.0, 2000.0, 26.954),
            ('TGCATGCATGCA', 0.0, 10.0, 0.0, 2000.0, 58.458),
            ('AGCGTAAGCTGATCGATCCT', 50.0, 3.0, 0.8, 250.0, 62.215),
        )
        for seq, mv, dv, dntp, dna, expected in cases:
            tm = bindings.calc_tm(
                seq,
                mv_conc=mv,
                dv_conc=dv,
                dntp_conc=dntp,
                dna_conc=dna,
                **kw,
            )
            self.assertAlmostEqual(tm, expected, delta=0.01, msg=seq)

    def test_calc_tm_owczarzy_matches_eq16(self) -> None:
        '''calc_tm with the Owczarzy correction must match an independent
        implementation of Eq. 16 across lengths and salt conditions where
        the divalent correction applies.
        '''
        rng = random.Random(178)
        n_checked = 0
        while n_checked < 300:
            seq = ''.join(
                rng.choice('ACGT') for _ in range(rng.randint(8, 36))
            )
            mv = rng.choice((0.0, 0.0, 10.0, 25.0, 50.0, 100.0))
            dv = rng.uniform(0.5, 20.0)
            dntp = rng.uniform(0.0, dv * 0.8)
            dna = rng.uniform(50.0, 2000.0)
            free_mg = (dv - dntp) / 1000.0
            if mv > 0 and math.sqrt(free_mg) / (mv / 1000.0) < 0.22:
                continue  # monovalent-dominated regime (Eq. 22), not Eq. 16
            kw: dict[str, Any] = {
                'dna_conc': dna,
                'tm_method': 'santalucia',
                'salt_corrections_method': 'owczarzy',
            }
            tm = bindings.calc_tm(
                seq, mv_conc=mv, dv_conc=dv, dntp_conc=dntp, **kw,
            )
            tm_1m = bindings.calc_tm(
                seq, mv_conc=1000.0, dv_conc=0.0, dntp_conc=0.0, **kw,
            )
            expected = _owczarzy_eq16_tm(tm_1m, seq, mv, dv, dntp)
            self.assertAlmostEqual(tm, expected, delta=1e-4, msg=seq)
            n_checked += 1

    def test_thermo_mismatch_stack_constants(self) -> None:
        '''Single-mismatch ("1x1 internal loop") stack enthalpies for AC/TC,
        CT/CA (-10 -> 0 cal/mol) and TA/AA (forbidden -> 4700 cal/mol) must
        match the corrected stackmm.dh.

        Expected values were produced by Primer3's ntthal.
        '''
        kw: dict[str, Any] = {
            'mv_conc': 50.0,
            'dv_conc': 1.5,
            'dntp_conc': 0.6,
            'dna_conc': 50.0,
            'temp_c': 37.0,
        }
        # (callable, args, tm, dg, dh, ds)
        cases = (
            # TA/AA, heterodimer
            (
                bindings.calc_heterodimer, ('GCGCTAGCGC', 'GCGCAAGCGC'),
                30.5630, -9853.88, -64200.0, -175.225,
            ),
            (
                bindings.calc_heterodimer,
                ('GCCCGGAAAGACACTA', 'TTTGACTTACC'),
                -23.0732, -1918.09, -38700.0, -118.594,
            ),
            # TA/AA, hairpin (2.6.1 finds no hairpin at all)
            (
                bindings.calc_hairpin, ('TTCAATGGGCCATAGAA',),
                25.0873, 1030.55, -25800.0, -86.5083,
            ),
            # TA/AA, homodimer
            (
                bindings.calc_homodimer, ('GCTTACCTAAGGCAAGC',),
                16.7149, -6483.84, -67600.0, -197.054,
            ),
            # AC/TC and/or CT/CA: -10 -> 0 cal/mol shifts dH by +10 per stack
            (
                bindings.calc_heterodimer,
                ('GGCCCTAACACCG', 'ATCGCTGACCAGC'),
                -76.4649, -1465.18, -16900.0, -49.7657,
            ),
        )
        for func, args, tm, dg, dh, ds in cases:
            res = func(*args, **kw)
            msg = '{}{}'.format(func.__name__, args)
            self.assertTrue(res.structure_found, msg=msg)
            self.assertAlmostEqual(res.tm, tm, delta=0.01, msg=msg)
            self.assertAlmostEqual(res.dg, dg, delta=0.1, msg=msg)
            self.assertAlmostEqual(res.dh, dh, delta=1.0, msg=msg)
            self.assertAlmostEqual(res.ds, ds, delta=0.01, msg=msg)

    def test_thermo_triloop_tetraloop_tables(self) -> None:
        '''Hairpins closed by special triloop / tetraloop table entries must
        be scored correctly
        '''
        kw: dict[str, Any] = {
            'mv_conc': 50.0,
            'dv_conc': 1.5,
            'dntp_conc': 0.6,
            'dna_conc': 50.0,
            'temp_c': 37.0,
        }
        # (seq, tm, dg, dh, ds) from upstream primer3's ntthal (HAIRPIN).
        cases = (
            ('GCGCCGAAGGCGC', 92.8281, -6132.31, -40200.0, -109.843),  # CGAAG
            ('GCGCCAAAAGGCGC', 71.5852, -4213.61, -42000.0, -121.833),  # CAAAAG
            ('GCGCCGATAGGCGC', 91.4506, -6824.98, -45700.0, -125.343),
        )
        for seq, tm, dg, dh, ds in cases:
            res = bindings.calc_hairpin(seq, **kw)
            self.assertAlmostEqual(res.tm, tm, delta=0.01, msg=seq)
            self.assertAlmostEqual(res.dg, dg, delta=0.1, msg=seq)
            self.assertAlmostEqual(res.dh, dh, delta=1.0, msg=seq)
            self.assertAlmostEqual(res.ds, ds, delta=0.01, msg=seq)

    def test_calc_hairpin(self) -> None:
        '''Test basic hairpin input'''
        for _ in range(1):
            self.rand_args()
            binding_res = bindings.calc_hairpin(
                seq=self.seq1,
                mv_conc=self.mv_conc,
                dv_conc=self.dv_conc,
                dntp_conc=self.dntp_conc,
                dna_conc=self.dna_conc,
                temp_c=self.temp_c,
                max_loop=self.max_loop,
                output_structure=True,
            )
            wrapper_res = wrappers.calc_hairpin(
                seq=self.seq1,
                mv_conc=self.mv_conc,
                dv_conc=self.dv_conc,
                dntp_conc=self.dntp_conc,
                dna_conc=self.dna_conc,
                temp_c=self.temp_c,
                max_loop=self.max_loop,
            )
            self.assertAlmostEqual(binding_res.tm, wrapper_res.tm, 2)
            self.check_drawing(binding_res, self.seq1, None)

    def test_calc_homodimer(self) -> None:
        '''Test basic homodimer input'''
        for _ in range(100):
            self.rand_args()
            binding_res = bindings.calc_homodimer(
                seq=self.seq1,
                mv_conc=self.mv_conc,
                dv_conc=self.dv_conc,
                dntp_conc=self.dntp_conc,
                dna_conc=self.dna_conc,
                temp_c=self.temp_c,
                max_loop=self.max_loop,
                output_structure=True,
            )
            wrapper_res = wrappers.calc_homodimer(
                seq=self.seq1,
                mv_conc=self.mv_conc,
                dv_conc=self.dv_conc,
                dntp_conc=self.dntp_conc,
                dna_conc=self.dna_conc,
                temp_c=self.temp_c,
                max_loop=self.max_loop,
            )
            self.assertAlmostEqual(binding_res.tm, wrapper_res.tm, 2)

            self.check_drawing(binding_res, self.seq1, self.seq1)

    def test_calc_heterodimer(self) -> None:
        '''Test basic heterodimer input'''
        for _ in range(100):
            self.rand_args()
            binding_res = bindings.calc_heterodimer(
                seq1=self.seq1,
                seq2=self.seq2,
                mv_conc=self.mv_conc,
                dv_conc=self.dv_conc,
                dntp_conc=self.dntp_conc,
                dna_conc=self.dna_conc,
                temp_c=self.temp_c,
                max_loop=self.max_loop,
                output_structure=True,
            )
            wrapper_res = wrappers.calc_heterodimer(
                seq1=self.seq1,
                seq2=self.seq2,
                mv_conc=self.mv_conc,
                dv_conc=self.dv_conc,
                dntp_conc=self.dntp_conc,
                dna_conc=self.dna_conc,
                temp_c=self.temp_c,
                max_loop=self.max_loop,
            )
            self.assertAlmostEqual(binding_res.tm, wrapper_res.tm, 2)

            self.check_drawing(binding_res, self.seq1, self.seq2)
            # Ensure that order of sequences does not matter
            binding_12_res = bindings.calc_heterodimer(
                seq1=self.seq1,
                seq2=self.seq2,
                mv_conc=self.mv_conc,
                dv_conc=self.dv_conc,
                dntp_conc=self.dntp_conc,
                dna_conc=self.dna_conc,
                temp_c=self.temp_c,
                max_loop=self.max_loop,
                output_structure=True,
            )
            binding_21_res = bindings.calc_heterodimer(
                seq1=self.seq2,
                seq2=self.seq1,
                mv_conc=self.mv_conc,
                dv_conc=self.dv_conc,
                dntp_conc=self.dntp_conc,
                dna_conc=self.dna_conc,
                temp_c=self.temp_c,
                max_loop=self.max_loop,
            )
            self.assertAlmostEqual(binding_12_res.tm, binding_21_res.tm, 2)

    def test_max_length_heterodimer(self) -> None:
        '''Test longest heterodimer input of 10000 mer per `THAL_MAX_SEQ` '''
        self.rand_args()

        seq_small = ''.join([
            random.choice('ATGC') for _ in
            range(59)  # max size for sequence
        ])
        seq_big = ''.join([
            random.choice('ATGC') for _ in
            range(10000)  # max size for sequence 2
        ])
        binding_res = bindings.calc_heterodimer(
            seq1=seq_small,
            seq2=seq_big,
            mv_conc=self.mv_conc,
            dv_conc=self.dv_conc,
            dntp_conc=self.dntp_conc,
            dna_conc=self.dna_conc,
            temp_c=self.temp_c,
            max_loop=self.max_loop,
            output_structure=True,
        )
        wrapper_res = wrappers.calc_heterodimer(
            seq1=seq_small,
            seq2=seq_big,
            mv_conc=self.mv_conc,
            dv_conc=self.dv_conc,
            dntp_conc=self.dntp_conc,
            dna_conc=self.dna_conc,
            temp_c=self.temp_c,
            max_loop=self.max_loop,
        )
        self.assertAlmostEqual(binding_res.tm, wrapper_res.tm, 2)

        self.check_drawing(binding_res, seq_small, seq_big)
        # Ensure that order of sequences does not matter
        binding_12_res = bindings.calc_heterodimer(
            seq1=seq_small,
            seq2=seq_big,
            mv_conc=self.mv_conc,
            dv_conc=self.dv_conc,
            dntp_conc=self.dntp_conc,
            dna_conc=self.dna_conc,
            temp_c=self.temp_c,
            max_loop=self.max_loop,
            output_structure=True,
        )
        binding_21_res = bindings.calc_heterodimer(
            seq1=seq_big,
            seq2=seq_small,
            mv_conc=self.mv_conc,
            dv_conc=self.dv_conc,
            dntp_conc=self.dntp_conc,
            dna_conc=self.dna_conc,
            temp_c=self.temp_c,
            max_loop=self.max_loop,
        )
        self.assertAlmostEqual(binding_12_res.tm, binding_21_res.tm, 2)

    def test_calc_end_stability(self) -> None:
        '''Test calc_end_stability'''
        for _ in range(100):
            self.rand_args()
            binding_res = bindings.calc_end_stability(
                seq1=self.seq1,
                seq2=self.seq2,
                mv_conc=self.mv_conc,
                dv_conc=self.dv_conc,
                dntp_conc=self.dntp_conc,
                dna_conc=self.dna_conc,
                temp_c=self.temp_c,
                max_loop=self.max_loop,
            )
            wrapper_res = wrappers.calc_end_stability(
                seq1=self.seq1,
                seq2=self.seq2,
                mv_conc=self.mv_conc,
                dv_conc=self.dv_conc,
                dntp_conc=self.dntp_conc,
                dna_conc=self.dna_conc,
                temp_c=self.temp_c,
                max_loop=self.max_loop,
            )
            self.assertAlmostEqual(binding_res.tm, wrapper_res.tm, 2)

    def test_correction_methods(self) -> None:
        '''Test different correction_methods'''
        self.rand_args()
        for sc_method in ['schildkraut', 'santalucia', 'owczarzy']:
            for tm_method in ['breslauer', 'santalucia']:
                binding_tm = bindings.calc_tm(
                    seq=self.seq1,
                    mv_conc=self.mv_conc,
                    dv_conc=self.dv_conc,
                    dntp_conc=self.dntp_conc,
                    dna_conc=self.dna_conc,
                    tm_method=tm_method,
                    salt_corrections_method=sc_method,
                )
                wrapper_tm = wrappers.calc_tm(
                    seq=self.seq1,
                    mv_conc=self.mv_conc,
                    dv_conc=self.dv_conc,
                    dntp_conc=self.dntp_conc,
                    dna_conc=self.dna_conc,
                    tm_method=tm_method,
                    salt_corrections_method=sc_method,
                )
                self.assertAlmostEqual(binding_tm, wrapper_tm, delta=0.5)

        self.assertRaises(
            ValueError,
            bindings.calc_tm,
            seq=self.seq1,
            mv_conc=self.mv_conc,
            dv_conc=self.dv_conc,
            dntp_conc=self.dntp_conc,
            dna_conc=self.dna_conc,
            tm_method='not_a_tm_method',
        )

    def test_memory_leaks(self) -> None:
        '''Leak check for the thermodynamic calc bindings.

        Exercises the ``output_structure`` path (raw ``malloc`` of the ASCII
        structure buffer) and ``calc_tm`` on one shared ``ThermoAnalysis``
        instance. Tracemalloc bounds the Python/PyMem growth deterministically;
        a warmed-up peak-RSS bound guards the raw-malloc structure buffers.
        '''
        self.rand_args()
        ta = thermoanalysis.ThermoAnalysis()
        s1, s2 = self.seq1, self.seq2

        def _work():
            '''Run one Tm plus each structure-output calculation'''
            ta.calc_tm(s1)
            ta.calc_heterodimer(s1, s2, output_structure=True)
            ta.calc_homodimer(s1, output_structure=True)
            ta.calc_hairpin(s1, output_structure=True)

        _leakcheck.assert_no_leak(
            self,
            _work,
            iters=200,
            warmup=100,
            max_tracemalloc_kib=64,
            max_peak_rss_kib=4096,
        )

    def test_todict(self) -> None:
        '''Unit test coverage for ``Thermoanalysis.todict``'''
        args = {
            'mv_conc': 51.0,
            'dv_conc': 1.7,
            'dntp_conc': 0.5,
            'dna_conc': 52.0,
            'temp_c': 36.0,
            'max_loop': 31,
            'max_nn_length': 35,
            'tm_method': 'santalucia',
            'salt_correction_method': 'santalucia',
        }
        ta = thermoanalysis.ThermoAnalysis(**args)
        dict_out = ta.todict()
        for k, v in args.items():
            assert v == dict_out[k]

    def test_calc_tm_acgt_validation(self) -> None:
        '''Test that calc_tm properly validates and converts ACGT sequences'''
        # Test uppercase ACGT
        seq = 'ACGT' * 10
        tm1 = bindings.calc_tm(seq)
        self.assertTrue(tm1 > 0)  # Should get a valid Tm

        # Test lowercase conversion
        seq_lower = 'acgt' * 10
        tm2 = bindings.calc_tm(seq_lower)
        self.assertEqual(tm1, tm2)  # Should get same Tm after conversion

        # Test mixed case
        seq_mixed = 'AcGt' * 10
        tm3 = bindings.calc_tm(seq_mixed)
        self.assertEqual(tm1, tm3)  # Should get same Tm after conversion

        # Test invalid bases
        with self.assertRaises(ValueError) as cm:
            bindings.calc_tm('ACGTN')
        self.assertIn("'N'", str(cm.exception))

        # Test bytes input
        seq_bytes = b'ACGT' * 10
        tm4 = bindings.calc_tm(seq_bytes)
        self.assertEqual(tm1, tm4)  # Should handle bytes input correctly

        # Test lowercase bytes
        seq_bytes_lower = b'acgt' * 10
        tm5 = bindings.calc_tm(seq_bytes_lower)
        self.assertEqual(tm1, tm5)  # Should handle lowercase bytes correctly

        # Test invalid bytes
        with self.assertRaises(ValueError) as cm:
            bindings.calc_tm(b'ACGTN')
        self.assertIn("'N'", str(cm.exception))


def suite() -> unittest.TestSuite:
    '''Run all tests'''
    s = unittest.TestSuite()
    s.addTests((
        unittest.makeSuite(TestLowLevelBindings),
    ))
    return s


if __name__ == '__main__':
    runner = unittest.TextTestRunner()
    test_suite = suite()
    runner.run(test_suite)
