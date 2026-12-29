# Copyright (C) 2023. Ben Pruitt & Nick Conway;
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
tests.test_threadsafe
~~~~~~~~~~~~~~~~~~~~~~~~~

Unit tests for the :class:`thermoanalysis.ThermoAnalysis` calls are thread-safe
using the new `thalflex` code

NOTE: It's challenging to get a race condition to compromise thread safety
as the thal() calls are very fast

'''
import random
import threading
import time
import unittest
from typing import Any

from primer3 import (  # type: ignore
    bindings,
    thermoanalysis,
)


def make_random_params() -> dict[str, Any]:
    '''
    Returns:
        dictionary of random parameters for a call  to
        :meth`ThermoAnalysis.set_thermo_args`

    '''
    return dict(
        mv_conc=random.uniform(1, 200),
        dv_conc=random.uniform(0, 40),
        dntp_conc=random.uniform(0, 20),
        dna_conc=random.uniform(0, 200),
        temp_c=random.randint(10, 70),
        max_loop=random.randint(10, 30),
    )


def make_rand_seq_pair() -> dict[str, str]:
    '''
    Returns:
        dictionary of 2 unique sequences keyed by seq1 and seq2
    '''
    return dict(
        seq1=''.join([
            random.choice('ATGC')
            for _ in range(random.randint(20, 59))
        ]),
        seq2=''.join([
            random.choice('ATGC')
            for _ in range(random.randint(20, 59))
        ]),
    )


class TestThermoAnalysisInThread(unittest.TestCase):

    def setUp(self) -> None:
        '''Set up test case'''
        random.seed(42)  # Make random operations deterministic

    def _generate_random_sequence(self, base_seq: str, i: int) -> str:
        '''Generate a deterministic random sequence based on index

        Args:
            base_seq: Base sequence to append to
            i: Thread index to use as seed

        Returns:
            Base sequence with deterministic random suffix
        '''
        # Use a new seed based on thread index to ensure deterministic but
        # different sequences
        local_random = random.Random(42 + i)
        return base_seq + ''.join([
            local_random.choice('ATGC') for _ in
            range(60)
        ])

    def _generate_quality_list(self, length: int, i: int) -> list[int]:
        '''Generate a deterministic list of quality scores

        Args:
            length: Length of quality score list to generate
            i: Thread index to use as seed

        Returns:
            list of quality scores between 20 and 90
        '''
        # Use a new seed based on thread index to ensure deterministic but
        # different scores
        local_random = random.Random(42 + i)
        return [
            local_random.randint(20, 90)
            for _ in range(length)
        ]

    def test_calc_heterodimer_thread_safety(self):
        '''Test `calc_heterodimer` (and by extension all thal-dependents) for
        thread safety.
        '''
        def het_thread(
                _results_list,
                i,
        ):
            _taf = thermoanalysis.ThermoAnalysis()
            _params = make_random_params()
            _taf.set_thermo_args(
                **_params,
            )
            _seq_pair = make_rand_seq_pair()
            _res = _taf.calc_heterodimer(
                **_seq_pair,
            )
            _results_list[i] = (_res, _params, _seq_pair)

        thread_count = 10
        results_list = [None] * thread_count
        thread_list = []
        t0 = time.time()
        # 1. Run in threads
        for i in range(thread_count):
            t = threading.Thread(
                target=het_thread,
                args=(results_list, i),
            )
            thread_list.append(t)
            t.start()

        for t in thread_list:
            t.join()

        print(f'total: {(time.time() - t0):0.2}')

        taf = thermoanalysis.ThermoAnalysis()
        t0 = time.time()

        # 2. Compare threaded results to sequential results
        for res, params, seq_pair in results_list:
            taf.set_thermo_args(
                **params,
            )
            new_res = taf.calc_heterodimer(
                **seq_pair,
            )
            self.assertEqual(new_res.tm, res.tm)
            self.assertEqual(new_res.dh, res.dh)
        print(f'total: {(time.time() - t0):0.2}')

    def test_primer_design_thread_safety(self):
        '''Test primer design (`run_design`) for thread safety

        '''
        def tdesign_run(_global_args, _results_list, i):
            base_seq = (
                'GCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCCTACATTTTAGCATCAGT'
                'GAGTACAGCATGCTTACTGGAAGAGAGGGTCATGCAACAGATTAGGAGGTAAGT'
                'TTGCAAAGGCAGGCTAAGGAGGAGACGCACTGAATGCCATGGTAAGAACTCTGG'
                'ACATAAAAATATTGGAAGTTGTTGAGCAAGTNAAAAAAATGTTTGGAAGTGTTA'
                'CTTTAGCAATGGCAAGAATGATAGTATGGAATAGATTGGCAGAATGAAGGCAAA'
                'ATGATTAGACATATTGCATTAAGGTAAAAAATGATAACTGAAGAATTATGTGCC'
                'ACACTTATTAATAAGAAAGAATATGTGAACCTTGCAGATGTTTCCCTCTAGTAG'
            )
            sequence_template = self._generate_random_sequence(
                base_seq=base_seq,
                i=i,
            )
            quality_list = self._generate_quality_list(
                length=len(sequence_template),
                i=i,
            )
            seq_args = {
                'SEQUENCE_ID': 'MH1000',
                'SEQUENCE_TEMPLATE': sequence_template,
                'SEQUENCE_QUALITY': quality_list,
                'SEQUENCE_INCLUDED_REGION': (36, 342),
            }
            _taf = thermoanalysis.ThermoAnalysis()
            result = _taf.run_design(
                global_args=_global_args,
                seq_args=seq_args,
                misprime_lib=None,
                mishyb_lib=None,
            )
            _results_list[i] = (result, seq_args, i)

        thread_count = 10
        results_list = [None] * thread_count
        thread_list = []
        t0 = time.time()

        global_args = {
            'PRIMER_OPT_SIZE': 20,
            'PRIMER_PICK_INTERNAL_OLIGO': 1,
            'PRIMER_INTERNAL_MAX_SELF_END': 8,
            'PRIMER_MIN_SIZE': 18,
            'PRIMER_MAX_SIZE': 25,
            'PRIMER_OPT_TM': 60.0,
            'PRIMER_MIN_TM': 57.0,
            'PRIMER_MAX_TM': 63.0,
            'PRIMER_MIN_GC': 20.0,
            'PRIMER_MAX_GC': 80.0,
            'PRIMER_MAX_POLY_X': 100,
            'PRIMER_INTERNAL_MAX_POLY_X': 100,
            'PRIMER_SALT_MONOVALENT': 50.0,
            'PRIMER_DNA_CONC': 50.0,
            'PRIMER_MAX_NS_ACCEPTED': 0,
            'PRIMER_MAX_SELF_ANY': 12,
            'PRIMER_MAX_SELF_END': 8,
            'PRIMER_PAIR_MAX_COMPL_ANY': 12,
            'PRIMER_PAIR_MAX_COMPL_END': 8,
            'PRIMER_PRODUCT_SIZE_RANGE': [
                [75, 100],
                [100, 125],
                [125, 150],
                [150, 175],
                [175, 200],
                [200, 225],
            ],
        }

        # 3. Run in threads
        t0 = time.time()
        for i in range(thread_count):
            t = threading.Thread(
                target=tdesign_run,
                args=(global_args, results_list, i),
            )
            thread_list.append(t)
            t.start()
        print(f'total: {(time.time() - t0):0.2}')

        taf = thermoanalysis.ThermoAnalysis()
        t0 = time.time()
        # 4. Compare threaded results to sequential results
        for res, seq_args, i in results_list:
            new_res = taf.run_design(
                global_args=global_args,
                seq_args=seq_args,
                misprime_lib=None,
                mishyb_lib=None,
            )
            self.assertEqual(new_res, res)
        print(f'total: {(time.time() - t0):0.2}')


class TestBindingsInThread(unittest.TestCase):

    def test_bindings_thread_safety(self):
        '''Test the `bindings` functions for thread safety.

        They share a single module-level `ThermoAnalysis`, and each call sets
        its arguments (e.g. hairpin vs dimer alignment type) before running,
        so concurrent calls must not interfere with each other.
        '''
        def rand_seq(_random: random.Random) -> str:
            return ''.join(
                _random.choice('ATGC')
                for _ in range(_random.randint(15, 60))
            )

        def summary(seq: str) -> tuple[float, float, float]:
            return (
                bindings.calc_tm(seq),
                bindings.calc_hairpin(seq).dg,
                bindings.calc_homodimer(seq).dg,
            )

        local_random = random.Random(42)
        ref_seqs = [rand_seq(local_random) for _ in range(30)]
        expected = {seq: summary(seq) for seq in ref_seqs}

        thread_count = 8
        results_list: list[list[str]] = [[] for _ in range(thread_count)]

        def bindings_thread(i: int) -> None:
            _random = random.Random(42 + i)
            for _ in range(1000):
                seq1, seq2 = rand_seq(_random), rand_seq(_random)
                bindings.calc_hairpin(seq1, output_structure=True)
                bindings.calc_heterodimer(seq1, seq2, output_structure=True)
                seq = _random.choice(ref_seqs)
                if summary(seq) != expected[seq]:
                    results_list[i].append(seq)

        thread_list = [
            threading.Thread(target=bindings_thread, args=(i,))
            for i in range(thread_count)
        ]
        for t in thread_list:
            t.start()
        for t in thread_list:
            t.join()

        mismatches = [seq for res in results_list for seq in res]
        self.assertEqual(
            len(mismatches), 0,
            f'{len(mismatches)} wrong results, e.g. {mismatches[:3]}',
        )

    def test_errors_in_threads(self):
        '''Test that an error in one thread does not affect the others.

        Each thread has its own `ThermoAnalysis`. `thal` reports errors with
        `longjmp`, which must not jump into the stack of another thread.
        '''
        local_random = random.Random(42)

        def rand_seq(length: int) -> str:
            return ''.join(local_random.choice('ATGC') for _ in range(length))

        # `thal` rejects a pair of sequences that are both longer than 60 nt
        long_seq1, long_seq2 = rand_seq(100), rand_seq(100)
        seq1, seq2 = rand_seq(55), rand_seq(55)
        expected = thermoanalysis.ThermoAnalysis().calc_heterodimer(
            seq1, seq2,
        ).dg

        thread_count = 8
        failures = [0] * thread_count

        def error_thread(i: int) -> None:
            thermo_analysis = thermoanalysis.ThermoAnalysis()
            for _ in range(1000):
                try:
                    thermo_analysis.calc_heterodimer(
                        long_seq1, long_seq2,
                    ).check_exc()
                    failures[i] += 1
                except RuntimeError:
                    pass

        def valid_thread(i: int) -> None:
            thermo_analysis = thermoanalysis.ThermoAnalysis()
            for _ in range(1000):
                if thermo_analysis.calc_heterodimer(seq1, seq2).dg != expected:
                    failures[i] += 1

        thread_list = [
            threading.Thread(
                target=error_thread if i % 2 else valid_thread,
                args=(i,),
            )
            for i in range(thread_count)
        ]
        for t in thread_list:
            t.start()
        for t in thread_list:
            t.join()

        self.assertEqual(sum(failures), 0)
