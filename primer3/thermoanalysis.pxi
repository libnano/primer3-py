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

    # The fields are used through the shadow struct `p3_thal_args_t`; they are
    # declared here only so that `thermoanalysis.pyx` can check at import that
    # the shadow struct has the same layout.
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


cdef extern from "p3_exit_codes.h":
    const int P3_EXIT_OK
    const int P3_EXIT_OUT_OF_MEMORY
    const int P3_EXIT_INPUT_ERROR
    const int P3_EXIT_PROGRAM_ERROR


# NOTE: Only the fields that the bindings use are declared. The compiler takes
# the layout from the header.
cdef extern from "libprimer3.h":
    ctypedef struct pr_append_str:
        char* data

    ctypedef struct p3_global_settings:
        pass

    # `seq_args` is also the name of a Python argument
    ctypedef struct seq_args_t "seq_args":
        pass

    ctypedef struct p3retval:
        int tag_error  # 1 if the error is in the tags

    const char* libprimer3_release()

    void init_pr_append_str(pr_append_str *s)
    void destroy_pr_append_str_data(pr_append_str *str)

    p3_global_settings* p3_create_global_settings()
    void p3_destroy_global_settings(p3_global_settings*)

    seq_args_t* create_seq_arg()
    void destroy_seq_args(seq_args_t*)

    int p3_get_rv_error_code(const p3retval*)
    void destroy_p3retval(p3retval*)

    # Frees what the library keeps for the calling thread
    void destroy_dpal_thal_arg_holder()


cdef extern from "read_boulder.h":
    ctypedef struct p3_record_state:
        pass

    p3_record_state* p3_begin_record(
        p3_global_settings *pa,
        seq_args_t *sa,
        pr_append_str *fatal_err,
        pr_append_str *nonfatal_err,
    )
    int p3_set_tag(p3_record_state *rec, const char *tag, const char *value)
    int p3_init_library(p3_record_state *rec, const char *tag)
    int p3_add_library_sequence(
        p3_record_state *rec,
        const char *tag,
        const char *name,
        const char *sequence,
    )
    p3retval* p3_run_record(p3_record_state *rec) nogil
    void p3_destroy_record(p3_record_state *rec)


cdef extern from "print_boulder.h":
    const int P3_NO_NUMBER

    ctypedef struct p3_output_functions:
        int (*text)(
            void *context, const char *group, int number, const char *field,
            const char *text,
        ) noexcept
        int (*integer)(
            void *context, const char *group, int number, const char *field,
            int value,
        ) noexcept
        int (*number)(
            void *context, const char *group, int number, const char *field,
            double value,
        ) noexcept
        int (*position)(
            void *context, const char *group, int number, const char *field,
            int start, int length,
        ) noexcept
        int (*library_hit)(
            void *context, const char *group, int number, const char *field,
            double score, const char *name,
        ) noexcept

    int p3_output_tags(
        const p3_global_settings *pa,
        const seq_args_t *sa,
        const p3retval *retval,
        const p3_output_functions *functions,
        void *context,
    )
