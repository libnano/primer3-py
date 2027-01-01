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
using the Primer3 `thal` code

NOTE: It's challenging to get a race condition to compromise thread safety
as the thal() calls are very fast

'''
import os.path as op
import random
import shutil
import sys
import tempfile
import threading
import time
import unittest
from concurrent.futures import ThreadPoolExecutor
from typing import (
    Any,
    Callable,
)

from primer3 import (  # type: ignore
    argdefaults,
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


def rand_seq(_random: Any, length: int) -> str:
    '''
    Args:
        _random: The `random` module or a :class:`random.Random`
        length: Length of the sequence

    Returns:
        random DNA sequence
    '''
    return ''.join(_random.choice('ATGC') for _ in range(length))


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


def run_in_threads(
        worker: Callable[[int], Any],
        thread_count: int,
) -> list[Any]:
    '''Run `worker(i)` for each `i` in its own thread, all starting together

    Args:
        worker: Function to run, called with the index of the thread
        thread_count: Number of threads

    Returns:
        list of the return values, in order of the thread index

    Raises:
        Any exception raised in a worker. (With a plain `threading.Thread` it
        would only be printed and the test would pass.)
    '''
    barrier = threading.Barrier(thread_count)

    def run(i: int) -> Any:
        barrier.wait()
        return worker(i)

    with ThreadPoolExecutor(max_workers=thread_count) as executor:
        futures = [executor.submit(run, i) for i in range(thread_count)]
    return [future.result() for future in futures]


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
        def het_thread(i):
            _taf = thermoanalysis.ThermoAnalysis()
            _params = make_random_params()
            _taf.set_thermo_args(
                **_params,
            )
            _seq_pair = make_rand_seq_pair()
            _res = _taf.calc_heterodimer(
                **_seq_pair,
            )
            return (_res, _params, _seq_pair)

        t0 = time.time()
        # 1. Run in threads
        results_list = run_in_threads(het_thread, thread_count=10)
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

    def test_hairpin_and_tm_thread_safety(self):
        '''Hairpins with structures and Tm calculations with the Owczarzy
        salt correction, which both release the GIL, give the same results in
        threads as in sequence.
        '''
        cases = []
        for i in range(400):
            seq = ''.join(
                random.choice('ACGT') for _ in range(random.randint(15, 59))
            )
            cases.append((seq, make_random_params()))

        def calculate(seq, params):
            taf = thermoanalysis.ThermoAnalysis()
            # set_thermo_args() sets every argument it is not given to its
            # default
            taf.set_thermo_args(**params, salt_corrections_method='owczarzy')
            assert taf.salt_correction_method == 'owczarzy'
            hairpin = taf.calc_hairpin(seq, output_structure=True)
            return (
                hairpin.tm,
                hairpin.dg,
                hairpin.ascii_structure,
                taf.calc_tm(seq),
            )

        expected = [calculate(seq, params) for seq, params in cases]
        thread_count = 8
        results: list[list[Any]] = [[] for _ in range(thread_count)]

        def work(i):
            for _ in range(5):
                results[i].append(
                    [calculate(seq, params) for seq, params in cases],
                )

        thread_list = [
            threading.Thread(target=work, args=(i,))
            for i in range(thread_count)
        ]
        for t in thread_list:
            t.start()
        for t in thread_list:
            t.join()
        for thread_results in results:
            self.assertEqual(len(thread_results), 5)
            for result in thread_results:
                self.assertEqual(result, expected)

    def test_bindings_thread_arguments(self):
        '''The functions of `primer3.bindings` use the arguments of their own
        call, also when other threads call them with other arguments at the
        same time (issue #187).
        '''
        seq = 'GTAAAACGACGGCCAGTCCCAGTCACGACGTTGTAAAACG'
        expected = {
            mv: (
                bindings.calc_homodimer(seq, mv_conc=mv).dg,
                bindings.calc_hairpin(seq, mv_conc=mv).dg,
                bindings.calc_tm(seq, mv_conc=mv),
            )
            for mv in (20, 200)
        }
        self.assertNotEqual(expected[20], expected[200])
        wrong: list[Any] = []

        def work(mv):
            for _ in range(500):
                got = (
                    bindings.calc_homodimer(seq, mv_conc=mv).dg,
                    bindings.calc_hairpin(seq, mv_conc=mv).dg,
                    bindings.calc_tm(seq, mv_conc=mv),
                )
                if got != expected[mv]:
                    wrong.append((mv, got))

        # Switch threads as often as possible, so that a thread is often
        # interrupted between setting its arguments and calculating
        switch_interval = sys.getswitchinterval()
        sys.setswitchinterval(1e-6)
        try:
            thread_list = [
                threading.Thread(target=work, args=(mv,))
                for mv in (20, 200) * 4
            ]
            for t in thread_list:
                t.start()
            for t in thread_list:
                t.join()
        finally:
            sys.setswitchinterval(switch_interval)
        self.assertEqual(wrong, [])

    def test_mixed_designs_in_threads(self):
        '''Designs run at the same time in several threads. A design with its
        own thermodynamic parameters, which belong to the process, must not
        change the others, and errors must stay in their thread.
        '''
        rng = random.Random(191)
        templates = [
            ''.join(rng.choice('ACGT') for _ in range(400)) for _ in range(4)
        ]
        with tempfile.TemporaryDirectory() as tmp_dir:
            params_dir = op.join(tmp_dir, 'params', '')
            shutil.copytree(
                op.join(argdefaults.LIBPRIMER3_DIR, 'primer3_config'),
                params_dir,
            )
            with open(op.join(params_dir, 'stack.dh')) as fd:
                values = fd.read()
            with open(op.join(params_dir, 'stack.dh'), 'w') as fd:
                fd.write(values.replace('-9800', '-5000'))

            jobs = []
            for template in templates:
                seq_args = {'SEQUENCE_TEMPLATE': template}
                lib = {'repeat': template[100:160]}
                jobs += [
                    (seq_args, {}, None),
                    (seq_args, {}, lib),
                    (seq_args, {'PRIMER_NUM_RETURN': 'x'}, None),
                    (seq_args, {'PRIMER_MIN_SIZE': 30}, None),
                    (
                        seq_args,
                        {'PRIMER_THERMODYNAMIC_PARAMETERS_PATH': params_dir},
                        None,
                    ),
                ]

            def _design(job):
                try:
                    return bindings.design_primers(*job)
                except (OSError, ValueError) as exc:
                    return type(exc), str(exc)

            expected = [_design(job) for job in jobs]
            for i in range(0, len(jobs), 5):
                plain, library, bad_tag, bad_args, params = expected[i:i + 5]
                self.assertNotEqual(plain, library)
                self.assertNotEqual(plain, params)
                self.assertIs(bad_tag[0], ValueError)
                self.assertIs(bad_args[0], OSError)
            with ThreadPoolExecutor(max_workers=8) as pool:
                results = list(pool.map(_design, jobs * 5))
        self.assertEqual(results, expected * 5)

    def test_primer_design_thread_safety(self):
        '''Test primer design (`run_design`) for thread safety

        '''
        def tdesign_run(i):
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
                global_args=global_args,
                seq_args=seq_args,
                misprime_lib=None,
                mishyb_lib=None,
            )
            return (result, seq_args)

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
        results_list = run_in_threads(tdesign_run, thread_count=10)
        print(f'total: {(time.time() - t0):0.2}')

        taf = thermoanalysis.ThermoAnalysis()
        t0 = time.time()
        # 4. Compare threaded results to sequential results
        for res, seq_args in results_list:
            new_res = taf.run_design(
                global_args=global_args,
                seq_args=seq_args,
                misprime_lib=None,
                mishyb_lib=None,
            )
            self.assertEqual(new_res, res)
        print(f'total: {(time.time() - t0):0.2}')

    def test_errors_in_threads(self):
        '''Test that an error in one thread does not affect the others.

        Each thread has its own `ThermoAnalysis`. `thal` reports errors with
        `longjmp`, which must not jump into the stack of another thread.
        '''
        # `thal` rejects a pair of sequences that are both longer than 60 nt
        long_seq1, long_seq2 = rand_seq(random, 100), rand_seq(random, 100)
        seq1, seq2 = rand_seq(random, 55), rand_seq(random, 55)
        expected = thermoanalysis.ThermoAnalysis().calc_heterodimer(
            seq1, seq2,
        ).dg

        def worker(i: int) -> int:
            thermo_analysis = thermoanalysis.ThermoAnalysis()
            failures = 0
            for _ in range(1000):
                if i % 2:
                    res = thermo_analysis.calc_heterodimer(
                        long_seq1, long_seq2,
                    )
                    try:
                        res.check_exc()
                        failures += 1
                    except RuntimeError:
                        pass
                else:
                    res = thermo_analysis.calc_heterodimer(seq1, seq2)
                    failures += res.dg != expected
            return failures

        self.assertEqual(sum(run_in_threads(worker, thread_count=8)), 0)

    def test_owczarzy_thread_safety(self):
        '''Test the Owczarzy salt correction of `calc_tm` for thread safety.

        Its coefficients depend on the concentrations, so threads with
        different concentrations must not share them.
        '''
        # Ratio of sqrt(free Mg2+) to monovalent cations (both in M). Some
        # coefficients depend on `mv_conc` from 0.22 up to 6.0, but not above.
        conditions = [
            dict(mv_conc=50., dv_conc=3., dntp_conc=0.),   # 1.10
            dict(mv_conc=150., dv_conc=5., dntp_conc=0.),  # 0.47
            dict(mv_conc=5., dv_conc=5., dntp_conc=0.),    # 14.1
            dict(mv_conc=20., dv_conc=8., dntp_conc=0.),   # 4.47
        ]
        seqs = [rand_seq(random, 20) for _ in range(50)]

        def calc_tms(condition: dict[str, float]) -> list[float]:
            thermo_analysis = thermoanalysis.ThermoAnalysis()
            thermo_analysis.set_thermo_args(
                salt_corrections_method='owczarzy',
                **condition,
            )
            return [thermo_analysis.calc_tm(seq) for seq in seqs]

        expected = [calc_tms(condition) for condition in conditions]
        # Each condition must give its own values, or mixing them up would
        # go unnoticed
        self.assertEqual(len({tms[0] for tms in expected}), len(conditions))

        def worker(i: int) -> int:
            j = i % len(conditions)
            return sum(
                calc_tms(conditions[j]) != expected[j] for _ in range(1000)
            )

        self.assertEqual(sum(run_in_threads(worker, thread_count=8)), 0)


class TestBindingsInThread(unittest.TestCase):

    def test_bindings_thread_safety(self):
        '''Test the `bindings` functions for thread safety.

        Each thread has its own `ThermoAnalysis`, and each call sets its
        arguments (e.g. hairpin vs dimer alignment type, concentrations)
        before running, so concurrent calls must not interfere with each other.
        '''
        def make_case(_random: random.Random) -> tuple[str, dict[str, Any]]:
            seq = rand_seq(_random, _random.randint(15, 60))
            return seq, dict(
                mv_conc=_random.uniform(10, 200),
                dv_conc=_random.uniform(0, 10),
                dntp_conc=_random.uniform(0, 2),
                dna_conc=_random.uniform(10, 200),
                temp_c=_random.randint(20, 60),
                max_loop=_random.randint(10, 30),
            )

        def summary(
                seq: str,
                params: dict[str, Any],
        ) -> tuple[float, float, float]:
            # `calc_tm` has no `temp_c` and `max_loop`
            tm_params = {
                k: v for k, v in params.items() if k.endswith('_conc')
            }
            return (
                bindings.calc_tm(seq, **tm_params),
                bindings.calc_hairpin(seq, **params).dg,
                bindings.calc_homodimer(seq, **params).dg,
            )

        local_random = random.Random(42)
        cases = [make_case(local_random) for _ in range(30)]
        expected = [summary(seq, params) for seq, params in cases]

        def worker(i: int) -> list[str]:
            _random = random.Random(42 + i)
            wrong = []
            for _ in range(1000):
                seq1, params = make_case(_random)
                seq2, _ = make_case(_random)
                bindings.calc_hairpin(seq1, output_structure=True, **params)
                bindings.calc_heterodimer(
                    seq1, seq2, output_structure=True, **params,
                )
                j = _random.randrange(len(cases))
                if summary(*cases[j]) != expected[j]:
                    wrong.append(cases[j][0])
            return wrong

        mismatches = [
            seq for wrong in run_in_threads(worker, thread_count=8)
            for seq in wrong
        ]
        self.assertEqual(
            len(mismatches), 0,
            f'{len(mismatches)} wrong results, e.g. {mismatches[:3]}',
        )

    def test_design_primers_thread_safety(self):
        '''Test `bindings.design_primers` for thread safety, together with
        thermodynamic calculations in the same threads.
        '''
        thread_count = 4
        local_random = random.Random(42)
        templates = [
            rand_seq(local_random, 300) for _ in range(thread_count)
        ]
        opt_sizes = [19, 20, 21, 22]

        def run(i: int) -> tuple[dict[str, Any], float]:
            design = bindings.design_primers(
                seq_args={'SEQUENCE_TEMPLATE': templates[i]},
                global_args={
                    'PRIMER_OPT_SIZE': opt_sizes[i],
                    'PRIMER_PRODUCT_SIZE_RANGE': [[75, 200]],
                },
            )
            hairpin = bindings.calc_hairpin(
                templates[i][:50], mv_conc=50. + 10 * i,
            )
            return design, hairpin.dg

        expected = [run(i) for i in range(thread_count)]
        for design, _ in expected:
            self.assertGreater(design['PRIMER_PAIR_NUM_RETURNED'], 0)

        def worker(i: int) -> int:
            return sum(run(i) != expected[i] for _ in range(20))

        self.assertEqual(sum(run_in_threads(worker, thread_count)), 0)
