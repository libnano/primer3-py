# cython: language_level=3
# Copyright (C) 2014-2020. Ben Pruitt & Nick Conway; Wyss Institute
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
thermoanalysis.pxi
~~~~~~~~~~~~~~~~~~

Cython INCLUDE file for thermoanalysis.pyx

'''

cdef extern from "thal.h":
    ctypedef enum thal_alignment_type:
        thal_any = 1,
        thal_end1 = 2,
        thal_end2 = 3,
        thal_hairpin = 4

    # The fields are used through the shadow structs `p3_thal_args_t` and
    # `p3_thal_results_t`; they are declared here only so that
    # `thermoanalysis.pyx` can check at import that the shadow structs have
    # the same layout.
    ctypedef struct thal_args:
        int type
        int maxLoop
        double mv
        double dv
        double dntp
        double dna_conc
        double temp
        int dimer
        double dmso_conc
        double dmso_fact
        double formamide_conc

    ctypedef struct thal_results:
        char msg[255]
        double temp
        double dg
        double ds
        double dh
        int align_end_1
        int align_end_2
        char* sec_struct

    ctypedef enum thal_mode:
        THL_FAST    = 0,    # calculate only
        THL_GENERAL = 1,    # print the values and the structure
        THL_DEBUG_F = 2,    # print the values of a dimer
        THL_DEBUG   = 3,    # print the values
        THL_STRUCT  = 4     # return the structure in `sec_struct`

    void destroy_thal_structures()
    void thal_restore_default_values()

    void thal(
        const unsigned char*,
        const unsigned char*,
        const thal_args*,
        const thal_mode,
        thal_results*,
    ) nogil


cdef extern from "oligotm.h":
    ctypedef enum tm_method_type:
        breslauer_auto      = 0,
        santalucia_auto     = 1,
        santalucia_2004     = 2

    ctypedef enum salt_correction_type:
        schildkraut    = 0,
        santalucia     = 1,
        owczarzy       = 2

    ctypedef struct tm_ret:
        double Tm
        double bound

    tm_ret seqtm(
            const char* seq,        # The sequence
            double dna_conc,        # DNA concentration (nanomolar).
            double salt_conc,       # Concentration of divalent cations (millimolar).
            double divalent_conc,   # Concentration of divalent cations (millimolar)
            double dntp_conc,       # Concentration of dNTPs (millimolar)
            double dmso_conc,       # Concentration of DMSO (%) default 0
            double dmso_fact,       # DMSO correction factor, default 0.6
            double formamide_conc,  # Concentration of formamide (mol/l)
            int    nn_max_len,      # The maximum sequence length for nn model
            tm_method_type  tm_method,              # See description above.
            salt_correction_type salt_corrections,  # See description above.
            double annealing_temp  # Actual annealing temperature of the PCR reaction
    ) nogil


cdef extern from "libprimer3.h":  # includes p3_seq_lib.h
    ctypedef struct pr_append_str:
        int storage_size
        char* data

    ctypedef struct seq_lib:
        pr_append_str error

    seq_lib* create_empty_seq_lib()

    void destroy_seq_lib(seq_lib *lib)
    int add_seq_to_seq_lib(
        seq_lib *lib,
        const char *seq,
        const char *seq_id_plus,
        const char *errfrag,
    )
    int reverse_complement_seq_lib(seq_lib *lib)


cdef extern from "masker.h":
    const int DEFAULT_WORD_LEN_2

    ctypedef struct formula_parameters:
        pass

    ctypedef struct masker_parameters:
        int window_size
        unsigned int nlists
        char* list_prefix
        formula_parameters** fp

    formula_parameters** create_default_formula_parameters(
        const char *,
        const char *,
        pr_append_str *,
    )
    void delete_formula_parameters(
        formula_parameters** fp,
        unsigned int nlists,
    )


# NOTE: Only the fields that the bindings use are declared. The compiler takes
# the layout from the header.
cdef extern from "libprimer3.h":
    ctypedef struct args_for_one_oligo_or_primer:
        seq_lib* repeat_lib

    ctypedef struct p3_global_settings:
        args_for_one_oligo_or_primer p_args
        args_for_one_oligo_or_primer o_args
        int mask_template
        int masking_parameters_changed
        int explain_flag
        masker_parameters mp

    # `seq_args` is also the name of a Python argument
    ctypedef struct seq_args_t "seq_args":
        pass

    ctypedef struct p3retval:
        pass

    const char* libprimer3_release()

    void init_pr_append_str(pr_append_str *s)
    void destroy_pr_append_str_data(pr_append_str *str)

    p3_global_settings* p3_create_global_settings()
    void p3_destroy_global_settings(p3_global_settings*)

    void p3_set_gs_primer_explain_flag(p3_global_settings *p, int val)

    seq_args_t* create_seq_arg()
    void destroy_seq_args(seq_args_t*)

    p3retval* choose_primers(
        const p3_global_settings*,
        seq_args_t*
    )
    void destroy_secondary_structures(
        const p3_global_settings *pa,
        p3retval *retval,
    )
    void destroy_p3retval(p3retval *)
    void destroy_dpal_thal_arg_holder()


cdef extern from "read_boulder.h":
    ctypedef struct read_boulder_record_results:
        int explain_flag
        int file_flag

    ctypedef enum p3_file_type:
        all_parameters    = 0,
        sequence          = 1,
        settings          = 2

    # Set from PRIMER_MASK_KMERLIST_PATH; kept until freed
    char* kmer_lists_path

    int P3_READ_OUT_OF_MEMORY

    int read_boulder_record_from_string(
        const char **input,
        const int *strict_tags,
        int echo_output,
        const p3_file_type read_file_type,
        p3_global_settings *pa,
        seq_args_t *sarg,
        pr_append_str *fatal_err,
        pr_append_str *nonfatal_err,
        pr_append_str *warnings,
        read_boulder_record_results *,
    )


cdef extern from "print_boulder.h":
    ctypedef enum p3_output_value_type:
        p3_value_string        = 0,
        p3_value_int           = 1,
        p3_value_int_pair      = 2,
        p3_value_double        = 3,
        p3_value_double_string = 4

    ctypedef struct p3_output_value:
        p3_output_value_type type
        const char *string
        int integer[2]
        double number
        int precision

    ctypedef int (*p3_output_fn)(
        void *ctx,
        const char *tag,
        const p3_output_value *value,
    ) noexcept

    int p3_output_record(
        const p3_global_settings *,
        const seq_args_t *,
        const p3retval *,
        int explain_flag,
        p3_output_fn output,
        void *ctx,
    )
