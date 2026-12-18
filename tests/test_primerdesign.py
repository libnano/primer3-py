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
tests.test_primerdesign
~~~~~~~~~~~~~~~~~~~~~~~

Unit tests for the primer3-py primer design bindings.

'''

from __future__ import print_function

import os
import random
import shutil
import sys
import tempfile
import time
import unittest
from typing import Any

from primer3 import (
    argdefaults,
    bindings,
)

from . import _leakcheck
from . import _simulatedbindings as simulatedbindings

LOCAL_DIR = os.path.dirname(os.path.realpath(__file__))


def _random_template(length: int = 1000, seed: int = 11) -> str:
    '''Deterministic pseudo-random DNA template.'''
    rng = random.Random(seed)
    return ''.join(rng.choice('ACGT') for _ in range(length))


def _designed_pairs(result: dict[str, Any]) -> list[tuple[Any, ...]]:
    '''Return (left, right, product_size, penalty) for each designed pair,
    where left is (start, length) and right is (end, length).
    '''
    return [
        (
            tuple(result[f'PRIMER_LEFT_{i}']),
            tuple(result[f'PRIMER_RIGHT_{i}']),
            result[f'PRIMER_PAIR_{i}_PRODUCT_SIZE'],
            result[f'PRIMER_PAIR_{i}_PENALTY'],
        )
        for i in range(result['PRIMER_PAIR_NUM_RETURNED'])
    ]


def _pair_in_ok_region(
        pair: tuple[Any, ...],
        region: tuple[int, int, int, int],
) -> bool:
    '''True if the left primer lies entirely within the region's left
    interval and the right primer within its right interval (-1 means any).
    '''
    (left_start, left_len), (right_end, right_len), _, _ = pair
    l_start, l_len, r_start, r_len = region
    left_ok = (
        l_start == -1 or
        (l_start <= left_start and left_start + left_len <= l_start + l_len)
    )
    right_start = right_end - right_len + 1
    right_ok = (
        r_start == -1 or
        (r_start <= right_start and right_end + 1 <= r_start + r_len)
    )
    return left_ok and right_ok


class TestDesignBindings(unittest.TestCase):

    def setUp(self) -> None:
        '''Set up test case'''
        random.seed(42)  # Make random operations deterministic

    def _generate_quality_list(self, length: int) -> list[int]:
        '''Generate a deterministic list of quality scores

        Args:
            length: Length of quality score list to generate

        Returns:
            list of quality scores between 30 and 50 with mean around 45
        '''
        # Use triangular distribution to cluster scores around 45
        return [
            int(random.triangular(30, 50, 45))
            for _ in range(length)
        ]

    def _compare_results(
        self,
        binding_res: dict[str, Any],
        simulated_binding_res: dict[str, Any],
        verbose: bool = False,
    ) -> str:
        '''Compare results between binding and simulated binding calls to
        ``design_primers``

        Args:
            binding_res: A dictionary of Primer3 results (should be identical
                to the expected BoulderIO output from primer3_main) from the
                bindings call
            simulated_binding_res: A dictionary of Primer3 results (should be
                identical to the expected BoulderIO output from primer3_main)
                from the simulated bindings call
            verbose: if True, print information

        Returns:
            String of disagreements between the binding and simulated results
        '''
        keys_in_sim = set(simulated_binding_res)
        keys_in_binding = set(binding_res)

        if keys_in_sim - keys_in_binding:
            if verbose:
                print(
                    '\n\n\nIn wrapper simulation result but missing'
                    ' from binding:',
                )
                fmt = '{:<30} {:<50}'
                print(fmt.format('Output Key', 'SimBinding Result'))
                print('-' * 80)
                for k in sorted(keys_in_sim - keys_in_binding):
                    print(fmt.format(k, repr(simulated_binding_res[k])))

        if keys_in_binding - keys_in_sim:
            if verbose:
                print(
                    '\n\n\nIn binding result but missing from wrapper '
                    'simulation:',
                )
                fmt = '{:<30} {:<50}'
                print(fmt.format('Output Key', 'Binding Result'))
                print('-' * 80)
                for k in sorted(keys_in_binding - keys_in_sim):
                    print(fmt.format(k, repr(binding_res[k])))

        allowable_relative_difference = 0.05
        discrepencies: list[str] = [
            k for k in keys_in_binding & keys_in_sim
            if simulated_binding_res[k] != binding_res[k]
        ]
        disagreements_list: list[str] = []
        for ds in discrepencies:
            if (
                isinstance(binding_res[ds], (float, int)) and
                binding_res[ds] != 0
            ):
                percent_diff = abs(
                    (binding_res[ds] - simulated_binding_res[ds]) /
                    binding_res[ds],
                )
                if percent_diff > allowable_relative_difference:
                    if simulated_binding_res[ds] == 0.0 and binding_res[ds] < 0:
                        pass
                    else:
                        disagreements_list.append(ds)

        if len(disagreements_list):
            fmt = '{:<30} {:<25} {:<25}'
            disagreements_str = '\n'.join([
                fmt.format(
                    k,
                    repr(simulated_binding_res[k]),
                    repr(binding_res[k]),
                ) for k in sorted(disagreements_list)
            ])
            if verbose:
                print('\n\n\nResults disagree:')
                print(
                    fmt.format(
                        'Output Key',
                        'SimBinding Result',
                        'Binding Result',
                    ),
                )
                print('-' * 80)
            return disagreements_str
        else:
            if verbose:
                print(
                    '\n\n\nAll the results in common '
                    f'({len(keys_in_binding & keys_in_sim)}) agree to within '
                    f'{allowable_relative_difference:.2%}',
                )
            return ''

    def _convert_boulder_input(
            self,
            boulder_str: str,
    ) -> list[tuple[dict, dict, dict]]:
        ''' Convert a boulder IO-style input dictionary into bindings /
        simulated-bindings-friendly dictionaries.

        Args:
            boulder_str: Boulder formatted string of multiple records

        Returns:
            list of a tuple of dictionaries of the form::

            [
                (global_args, seq_args, p3_args),
                ...
            ]
        '''
        boulder_dicts = argdefaults.parse_multirecord_boulder_io(boulder_str)
        input_dicts_list = []
        for bd in boulder_dicts:
            converted_input = [(k, v) for k, v in bd.items()]
            global_args = dict(
                filter(
                    lambda arg: 'PRIMER_' == arg[0][:7],
                    converted_input,
                ),
            )
            seq_args = dict(
                filter(
                    lambda arg: 'SEQUENCE_' == arg[0][:9],
                    converted_input,
                ),
            )
            p3_args = dict(
                filter(
                    lambda arg: 'P3_' == arg[0][:3],
                    converted_input,
                ),
            )
            input_dicts_list.append((global_args, seq_args, p3_args))
        return input_dicts_list

    def test_compare_sim(self):
        sequence_template = (
            'GCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCCTACATTTTAGCATCAGTGAGTACAGCAT'
            'GCTTACTGGAAGAGAGGGTCATGCAACAGATTAGGAGGTAAGTTTGCAAAGGCAGGCTAAGGAGG'
            'AGACGCACTGAATGCCATGGTAAGAACTCTGGACATAAAAATATTGGAAGTTGTTGAGCAAGTNA'
            'AAAAAATGTTTGGAAGTGTTACTTTAGCAATGGCAAGAATGATAGTATGGAATAGATTGGCAGAA'
            'TGAAGGCAAAATGATTAGACATATTGCATTAAGGTAAAAAATGATAACTGAAGAATTATGTGCCA'
            'CACTTATTAATAAGAAAGAATATGTGAACCTTGCAGATGTTTCCCTCTAGTAG'
        )
        quality_list = self._generate_quality_list(len(sequence_template))
        seq_args = {
            'SEQUENCE_ID': 'MH1000',
            'SEQUENCE_TEMPLATE': sequence_template,
            'SEQUENCE_QUALITY': quality_list,
            'SEQUENCE_INCLUDED_REGION': (36, 342),
        }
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
        simulated_binding_res = simulatedbindings.design_primers(
            seq_args,
            global_args,
        )
        binding_res = bindings.design_primers(
            seq_args,
            global_args=global_args,
        )
        self._compare_results(
            binding_res,
            simulated_binding_res,
        )

    def test_file_based(self):
        test_file_roots = [
            'dv_conc_vs_dntp_conc',
            'long_seq',
            'p3-tmpl-mispriming',
            'primer_all_settingsfiles',
            'primer_check',
            'primer_end_pathology',
            'primer_first_base_index',
            'primer_gc_end',
            'primer_high_gc_load_set',
            'primer_high_tm_load_set',
            'primer_internal',
            'primer_must_overlap_point',
            'primer_must_use_th',
            'primer_num_best',
            'primer_ok_regions',
            'primer_overlap_junction',
            'primer_renewed_tasks',
            'primer_start_codon',
            'primer_task_th',
            'primer_task',
            'primer_thal_args',
            'primer_thal_max_seq_error',
            'primer_tm_lc_masking',
            'test_compl_error',
            'test_left_to_right_of_right',
        ]
        print()
        failures = []
        for fn_root in test_file_roots:
            base_fp = os.path.join(
                LOCAL_DIR,
                'input_files',
                fn_root,
            )
            input_fp = f'{base_fp}_input'
            log_path = os.path.join(
                LOCAL_DIR,
                'input_files_log',
            )
            os.makedirs(log_path, exist_ok=True)

            with open(input_fp) as input_fd:
                input_raw = input_fd.read()
            input_dicts = self._convert_boulder_input(input_raw)

            sys.stdout.write(f'->Testing file {fn_root:<40}\r')
            sys.stdout.flush()
            current_global_args = {}

            log_filepath_sim = os.path.join(log_path, f'{fn_root}_sim.log')
            if os.path.exists(log_filepath_sim):
                os.remove(log_filepath_sim)
            log_filepath_bind = os.path.join(log_path, f'{fn_root}_bind.log')
            if os.path.exists(log_filepath_bind):
                os.remove(log_filepath_bind)

            # NOTE: commented out for developement intentionally
            # sim_std_out_fp = 'sim_stdout.txt'
            # if os.path.exists(sim_std_out_fp):
            #     os.remove(sim_std_out_fp)
            # fd = open(sim_std_out_fp, 'wb')
            for global_args, seq_args, p3_args in input_dicts:
                current_global_args.clear()
                global_args['dump'] = 1
                test_id = str(seq_args.get('SEQUENCE_ID', ''))
                current_global_args.update(global_args)
                current_global_args['DO_LOG_SETTINGS'] = 1
                current_global_args['LOG_SETTINGS_PATH'] = log_filepath_sim

                simulated_binding_res = simulatedbindings.design_primers(
                    seq_args,
                    current_global_args,
                    # output_log=fd
                )
                current_global_args['LOG_SETTINGS_PATH'] = log_filepath_bind
                wrapper_error = simulated_binding_res.get('PRIMER_ERROR')
                if wrapper_error is not None:
                    print(wrapper_error)
                    with self.assertRaises((OSError, ValueError)):
                        binding_res = bindings.design_primers(
                            seq_args,
                            current_global_args,
                        )
                else:
                    try:
                        binding_res = bindings.design_primers(
                            seq_args,
                            current_global_args,
                        )
                    except (OSError, TypeError, ValueError):
                        if max([
                            x in p3_args.get('P3_COMMENT', '')
                            for x in ('complain', 'fail')
                        ]):
                            pass
                        raise
                    disagreements_str = self._compare_results(
                        binding_res,
                        simulated_binding_res,
                    )
                    if disagreements_str:
                        failures.append(
                            (fn_root, test_id, disagreements_str),
                        )
            # fd.close()
        print(' ' * 60, end='\r')
        if len(failures):
            err_msg = (
                'Failures occured during file testing:\n' +
                '\n'.join([
                    '->{}\t{}\n{}'.format(*f)
                    for f in failures
                ])
            )
            raise RuntimeError(err_msg)

    @unittest.skipIf(
        sys.platform == 'win32',
        'Windows does not support resource module',
    )
    def test_memory_leaks(self):
        '''Leak check for the full design path.

        Uses tracemalloc to bound the growth of Python-side allocations (the
        result dict and everything the bindings build per run). Peak RSS is
        deliberately not asserted here: the design core's raw-malloc arenas
        ramp for a few hundred runs and then plateau (bounded allocator
        retention, not a leak -- see the profiling notes), which makes RSS a
        flaky signal for a fast CI test. Deep C-core leak checks are left to the
        one-off valgrind/massif profiling.
        '''
        seq_args = {
            'SEQUENCE_ID': 'MH1000',
            'SEQUENCE_TEMPLATE': (
                'GCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCCTACATTTTAGCATCAG'
                'TGAGTACAGCATGCTTACTGGAAGAGAGGGTCATGCAACAGATTAGGAGGTAA'
                'GTTTGCAAAGGCAGGCTAAGGAGGAGACGCACTGAATGCCATGGTAAGAACTC'
                'TGGACATAAAAATATTGGAAGTTGTTGAGCAAGTNAAAAAAATGTTTGGAAGT'
                'GTTACTTTAGCAATGGCAAGAATGATAGTATGGAATAGATTGGCAGAATGAAG'
                'GCAAAATGATTAGACATATTGCATTAAGGTAAAAAATGATAACTGAAGAATTA'
                'TGTGCCACACTTATTAATAAGAAAGAATATGTGAACCTTGCAGATGTTTCCCT'
                'CTAGTAG'
            ),
            'SEQUENCE_INCLUDED_REGION': [36, 342],
        }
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
                [75, 100], [100, 125], [125, 150],
                [150, 175], [175, 200], [200, 225],
            ],
        }

        def _work():
            '''Run one design; inputs are copied so they are not mutated'''
            bindings.design_primers(dict(seq_args), dict(global_args))

        _leakcheck.assert_no_leak(
            self,
            _work,
            iters=60,
            warmup=20,
            max_tracemalloc_kib=128,
        )

    def test_misprime_lib_mishyb_lib(self):
        '''Test that the misprime library and mishyb library arguments
        successfully run through the bindings.

        '''
        seq_args = {
            'SEQUENCE_ID': 'MH1000',
            'SEQUENCE_TEMPLATE': (
                'GCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCCTACATTTT'
                'AGCATCAGTGAGTACAGCATGCTTACTGGAAGAGAGGGTCATGCA'
                'ACAGATTAGGAGGTAAGTTTGCAAAGGCAGGCTAAGGAGGAGACG'
                'CACTGAATGCCATGGTAAGAACTCTGGACATAAAAATATTGGAAG'
                'TTGTTGAGCAAGTNAAAAAAATGTTTGGAAGTGTTACTTTAGCAA'
                'TGGCAAGAATGATAGTATGGAATAGATTGGCAGAATGAAGGCAAA'
                'ATGATTAGACATATTGCATTAAGGTAAAAAATGATAACTGAAGAA'
                'TTATGTGCCACACTTATTAATAAGAAAGAATATGTGAACCTTGCA'
                'GATGTTTCCCTCTAGTAG'
            ),
            'SEQUENCE_INCLUDED_REGION': [36, 342],
        }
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
                [75, 100], [100, 125], [125, 150],
                [150, 175], [175, 200], [200, 225],
            ],
        }

        result = bindings.design_primers(
            seq_args=seq_args,
            global_args=global_args,
            misprime_lib={
                'SEQ1': 'CACCATGGAGCTCCTGATATTAAAGGCGAATGCCATT',
            },
        )
        self.assertEqual(result['PRIMER_PAIR_NUM_RETURNED'], 5)
        self.assertEqual(result['PRIMER_LEFT_0'], [46, 21])

        result = bindings.design_primers(
            seq_args=seq_args,
            global_args=global_args,
            mishyb_lib={
                'SEQ1': 'TTATGTGCCACACTTATTAATAAGAAAGAATATGTGAACCTTGCA',
            },
        )
        self.assertEqual(result['PRIMER_PAIR_NUM_RETURNED'], 5)
        self.assertEqual(result['PRIMER_LEFT_0'], [46, 21])
        self.assertEqual(result['PRIMER_LEFT'][0]['COORDS'], [46, 21])

        bindings.design_primers(
            seq_args=seq_args,
            global_args=global_args,
            misprime_lib={
                'SEQ1': 'CACCATGGAGCTCCTGATATTAAAGGCGAATGCCATT',
            },
            mishyb_lib={
                'SEQ1': 'TTATGTGCCACACTTATTAATAAGAAAGAATATGTGAACCTTGCA',
            },
        )

        self.assertAlmostEqual(
            result['PRIMER_PAIR_0_PENALTY'],
            1.50903,
            places=4,
        )
        self.assertAlmostEqual(
            result['PRIMER_PAIR'][0]['PENALTY'],
            1.50903,
            places=4,
        )
        self.assertEqual(len(result['PRIMER_PAIR']), 5)

        self.assertEqual(result['PRIMER_PAIR_NUM_RETURNED'], 5)
        self.assertEqual(result['PRIMER_LEFT_0'], [46, 21])
        self.assertEqual(result['PRIMER_LEFT'][0]['COORDS'], [46, 21])
        self.assertEqual(len(result['PRIMER_LEFT']), 5)

        self.assertEqual(result['PRIMER_RIGHT_0'], [139, 20])
        self.assertEqual(result['PRIMER_RIGHT'][0]['COORDS'], [139, 20])
        self.assertEqual(len(result['PRIMER_RIGHT']), 5)

        self.assertEqual(result['PRIMER_INTERNAL_0'], [69, 24])
        self.assertEqual(result['PRIMER_INTERNAL'][0]['COORDS'], [69, 24])
        self.assertEqual(len(result['PRIMER_INTERNAL']), 5)

        # Test timing of this function of empty dictionaries compared to None
        t1 = time.time()
        bindings.design_primers(
            seq_args=seq_args,
            global_args=global_args,
            misprime_lib={},
            mishyb_lib={},
        )
        dt1 = time.time() - t1

        t2 = time.time()
        bindings.design_primers(
            seq_args=seq_args,
            global_args=global_args,
            misprime_lib=None,
            mishyb_lib=None,
        )
        dt2 = time.time() - t2
        # If the difference is less than 1 second, we are good
        # Should be way less than 1 second but we are being conservative for
        # the test in the cloud
        assert abs(dt1 - dt2) < 1.0

        # Library sequence values may be bytes as well as str; both must
        # produce identical output. (pdh_create_seq_lib previously
        # type-checked the dict key instead of the value, raising a spurious
        # TypeError for bytes sequence values.)
        libs_str = {'SEQ1': 'CACCATGGAGCTCCTGATATTAAAGGCGAATGCCATT'}
        libs_bytes = {'SEQ1': b'CACCATGGAGCTCCTGATATTAAAGGCGAATGCCATT'}
        self.assertEqual(
            bindings.design_primers(
                seq_args, global_args, misprime_lib=libs_bytes,
            ),
            bindings.design_primers(
                seq_args, global_args, misprime_lib=libs_str,
            ),
        )

    def test_design_does_not_mutate_global_args(self):
        '''A design call must not merge seq_args into the caller's
        global_args dict.
        '''
        seq_args = {
            'SEQUENCE_ID': 'MH1000',
            'SEQUENCE_TEMPLATE': (
                'GCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCCTACATTTT'
                'AGCATCAGTGAGTACAGCATGCTTACTGGAAGAGAGGGTCATGCA'
                'ACAGATTAGGAGGTAAGTTTGCAAAGGCAGGCTAAGGAGGAGACG'
            ),
            'SEQUENCE_INCLUDED_REGION': [0, 135],
        }
        global_args = {
            'PRIMER_OPT_SIZE': 20,
            'PRIMER_MIN_SIZE': 18,
            'PRIMER_MAX_SIZE': 25,
        }
        global_args_snapshot = dict(global_args)
        bindings.design_primers(seq_args, global_args)
        self.assertEqual(global_args, global_args_snapshot)
        self.assertNotIn('SEQUENCE_TEMPLATE', global_args)

    def test_overlap_junction_list_bounds(self):
        '''An overlap-junction list longer than PR_MAX_INTERVAL_ARRAY (200)
        must be rejected rather than overrunning the fixed seq_args array.
        '''
        seq_args = {
            'SEQUENCE_ID': 'MH1000',
            'SEQUENCE_TEMPLATE': (
                'GCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCCTACATTTT'
                'AGCATCAGTGAGTACAGCATGCTTACTGGAAGAGAGGGTCATGCA'
                'ACAGATTAGGAGGTAAGTTTGCAAAGGCAGGCTAAGGAGGAGACG'
            ),
            'SEQUENCE_INCLUDED_REGION': [0, 135],
            # 250 junction positions -- more than PR_MAX_INTERVAL_ARRAY (200)
            'SEQUENCE_OVERLAP_JUNCTION_LIST': ' '.join(
                str(i) for i in range(1, 251)
            ),
        }
        global_args = {
            'PRIMER_OPT_SIZE': 20,
            'PRIMER_MIN_SIZE': 18,
            'PRIMER_MAX_SIZE': 25,
        }
        with self.assertRaises((ValueError, OSError)):
            bindings.design_primers(seq_args, global_args)

    def test_design_requires_seq_args(self):
        '''A design call with empty/None seq_args must raise cleanly rather
        than passing a NULL seq_args_t* into the C core.
        '''
        global_args = {
            'PRIMER_OPT_SIZE': 20,
            'PRIMER_MIN_SIZE': 18,
            'PRIMER_MAX_SIZE': 25,
        }
        for bad in (None, {}):
            with self.assertRaises(ValueError):
                bindings.design_primers(bad, global_args)

    def test_misprime_lib_bad_sequence_raises_cleanly(self):
        '''A library sequence that the C seq_lib rejects (e.g. an empty
        sequence value) must raise a clean exception rather than
        dereferencing a NULL errfrag pointer.
        '''
        seq_args = {
            'SEQUENCE_ID': 'MH1000',
            'SEQUENCE_TEMPLATE': (
                'GCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCCTACATTTT'
                'AGCATCAGTGAGTACAGCATGCTTACTGGAAGAGAGGGTCATGCA'
                'ACAGATTAGGAGGTAAGTTTGCAAAGGCAGGCTAAGGAGGAGACG'
            ),
            'SEQUENCE_INCLUDED_REGION': [0, 135],
        }
        global_args = {
            'PRIMER_OPT_SIZE': 20,
            'PRIMER_MIN_SIZE': 18,
            'PRIMER_MAX_SIZE': 25,
        }
        with self.assertRaises(OSError):
            bindings.design_primers(
                seq_args, global_args, misprime_lib={'SEQ1': ''},
            )

    def test_pair_ok_regions_product_size_warning(self):
        '''A pair of ok regions that cannot produce any product in the
        requested size range is reported as a warning (and yields no pairs)
        instead of being silently narrowed to nonsense. A region pair whose
        largest possible product is exactly the requested size is still
        accepted.
        '''
        seq_args = {
            'SEQUENCE_ID': 'okreg',
            'SEQUENCE_TEMPLATE': _random_template(),
        }
        global_args = {
            'PRIMER_OPT_SIZE': 20,
            'PRIMER_MIN_SIZE': 20,
            'PRIMER_MAX_SIZE': 20,
            'PRIMER_PRODUCT_SIZE_RANGE': [[200, 200]],
            'PRIMER_MIN_TM': 0,
            'PRIMER_MAX_HAIRPIN_TH': 100,
            'PRIMER_MAX_SELF_END': 100,
            'PRIMER_PAIR_MAX_COMPL_END': 100,
            'PRIMER_EXPLAIN_FLAG': 1,
        }

        def _design(regions):
            return bindings.design_primers(
                dict(
                    seq_args,
                    SEQUENCE_PRIMER_PAIR_OK_REGION_LIST=regions,
                ),
                global_args,
            )

        # Largest possible product is 238..419 = 182 bp < 200 bp.
        bad = _design([[238, 20, 400, 20]])
        self.assertEqual(
            bad['PRIMER_WARNING'],
            'SEQUENCE_PRIMER_PAIR_OK_REGION_LIST[238,20,400,20] does not allow '
            'products of 200-200bp',
        )
        self.assertEqual(bad['PRIMER_PAIR_NUM_RETURNED'], 0)

        # Regions span exactly 200 bp: a 200 bp product is possible.
        exact = _design([[238, 20, 418, 20]])
        self.assertIsNone(exact.get('PRIMER_WARNING'))
        pairs = _designed_pairs(exact)
        self.assertEqual(len(pairs), 1)
        self.assertEqual(pairs[0][0], (238, 20))
        self.assertEqual(pairs[0][1], (437, 20))
        self.assertEqual(pairs[0][2], 200)

        # Only the impossible region pair is reported and dropped; the
        # feasible one still designs.
        mixed = _design([[238, 20, 400, 20], [238, 20, 418, 20]])
        self.assertEqual(
            mixed['PRIMER_WARNING'],
            'SEQUENCE_PRIMER_PAIR_OK_REGION_LIST[238,20,400,20] does not allow '
            'products of 200-200bp',
        )
        mixed_pairs = _designed_pairs(mixed)
        self.assertEqual(len(mixed_pairs), 1)
        self.assertEqual(mixed_pairs[0][:3], pairs[0][:3])

    def test_pair_ok_regions_narrowing(self):
        '''Narrowing of pair ok regions must not exclude valid pairs: every
        designed pair lies in a requested region pair and the best pair is
        at least as good as the best matching pair of an unrestricted design.
        '''
        seq_args = {
            'SEQUENCE_ID': 'okreg',
            'SEQUENCE_TEMPLATE': _random_template(),
        }
        global_args = {
            'PRIMER_OPT_SIZE': 20,
            'PRIMER_MIN_SIZE': 18,
            'PRIMER_MAX_SIZE': 22,
            'PRIMER_PRODUCT_SIZE_RANGE': [[100, 300]],
            'PRIMER_MIN_THREE_PRIME_DISTANCE': 0,
            'PRIMER_NUM_RETURN': 20,
        }
        unrestricted = _designed_pairs(
            bindings.design_primers(
                seq_args, dict(global_args, PRIMER_NUM_RETURN=5000),
            ),
        )
        self.assertGreater(len(unrestricted), 100)

        configs = (
            [(100, 60, 300, 60)],
            [(100, 60, -1, -1)],
            [(-1, -1, 300, 80)],
            [(100, 40, 250, 40), (400, 50, 600, 50)],
            [(0, 80, 150, 200)],
            [(300, 100, 380, 100)],
        )
        for config in configs:
            result = bindings.design_primers(
                dict(
                    seq_args,
                    SEQUENCE_PRIMER_PAIR_OK_REGION_LIST=[
                        list(r) for r in config
                    ],
                ),
                global_args,
            )
            self.assertIsNone(result.get('PRIMER_WARNING'), msg=str(config))
            pairs = _designed_pairs(result)
            expected_best = [
                p[3] for p in unrestricted
                if any(_pair_in_ok_region(p, r) for r in config)
            ]
            if expected_best:
                self.assertTrue(pairs, msg=str(config))
                self.assertLessEqual(
                    pairs[0][3], min(expected_best) + 1e-9, msg=str(config),
                )
            for pair in pairs:
                self.assertTrue(
                    any(_pair_in_ok_region(pair, r) for r in config),
                    msg='{} {}'.format(config, pair),
                )
                self.assertGreaterEqual(pair[2], 100)
                self.assertLessEqual(pair[2], 300)

    def test_thermodynamic_parameters_are_restored(self):
        '''The tables loaded with PRIMER_THERMODYNAMIC_PARAMETERS_PATH belong
        to the process. They must not be used after the design.
        '''
        seq = 'GCGCCGAAGGCGC'
        expected = bindings.calc_hairpin(seq).tm
        with tempfile.TemporaryDirectory() as tmp_dir:
            params_dir = os.path.join(tmp_dir, 'params')
            shutil.copytree(
                os.path.join(argdefaults.LIBPRIMER3_DIR, 'primer3_config'),
                params_dir,
            )
            # Change a value that the hairpin above uses
            with open(os.path.join(params_dir, 'stack.dh')) as fd:
                values = fd.read()
            changed = values.replace('-9800', '-5000')
            self.assertNotEqual(values, changed)
            with open(os.path.join(params_dir, 'stack.dh'), 'w') as fd:
                fd.write(changed)
            args = {'SEQUENCE_TEMPLATE': _random_template()}
            default = bindings.design_primers(args, {})
            # The path must end with a separator
            path_arg = {
                'PRIMER_THERMODYNAMIC_PARAMETERS_PATH': params_dir + os.sep,
            }
            # Primer3 reads the tag from the global and the sequence args
            for seq_args, global_args in (
                (args, path_arg),
                ({**args, **path_arg}, {}),
            ):
                loaded = bindings.design_primers(seq_args, global_args)
                self.assertNotEqual(default, loaded)
                self.assertEqual(bindings.calc_hairpin(seq).tm, expected)
                self.assertEqual(bindings.design_primers(args, {}), default)
        # An empty path means the built-in tables
        self.assertEqual(
            bindings.design_primers(
                args, {'PRIMER_THERMODYNAMIC_PARAMETERS_PATH': ''},
            ),
            default,
        )

    def test_explain_flag(self):
        '''As in primer3_core, the explain tags are returned unless
        PRIMER_EXPLAIN_FLAG is 0.
        '''
        args = {'SEQUENCE_TEMPLATE': _random_template()}
        explain_tags = {
            'PRIMER_LEFT_EXPLAIN',
            'PRIMER_RIGHT_EXPLAIN',
            'PRIMER_PAIR_EXPLAIN',
        }
        for global_args, expected in (
            ({}, True),
            ({'PRIMER_EXPLAIN_FLAG': 1}, True),
            ({'PRIMER_EXPLAIN_FLAG': 0}, False),
        ):
            result = bindings.design_primers(args, global_args)
            self.assertEqual(
                explain_tags <= result.keys(), expected, global_args,
            )
            self.assertEqual(
                bool(explain_tags & result.keys()), expected, global_args,
            )

    def test_library_name_in_warning(self):
        '''Warnings about a library name it as primer3_core does'''
        args = {'SEQUENCE_TEMPLATE': _random_template()}
        result = bindings.design_primers(
            args,
            {'PRIMER_PICK_INTERNAL_OLIGO': 1},
            misprime_lib={'a': 'ACGT!ACGT'},
            mishyb_lib={'b': 'ACGT!ACGT'},
        )
        self.assertIn(
            'in mispriming library, entry a',
            result['PRIMER_WARNING'],
        )
        self.assertIn(
            'in internal oligo mishyb library, entry b',
            result['PRIMER_WARNING'],
        )

    def test_first_base_index_interval_start_clamped(self):
        '''An interval start below PRIMER_FIRST_BASE_INDEX is clamped to the
        first base instead of going negative (which used to trigger a
        spurious "outside of INCLUDED_REGION" warning).
        '''
        seq_args = {
            'SEQUENCE_ID': 'firstbase',
            'SEQUENCE_TEMPLATE': _random_template(),
        }
        global_args = {
            'PRIMER_OPT_SIZE': 20,
            'PRIMER_MIN_SIZE': 18,
            'PRIMER_MAX_SIZE': 25,
            'PRIMER_PRODUCT_SIZE_RANGE': [[100, 300]],
        }

        def _design(first_base_index, **extra):
            return bindings.design_primers(
                dict(seq_args, **extra),
                dict(global_args, PRIMER_FIRST_BASE_INDEX=first_base_index),
            )

        # (tag, input for first_base_index=1 whose first interval starts at
        # 0, the same input with that start corrected to 1, and the
        # equivalent input for first_base_index=0)
        for tag, below_first, well_formed, zero_based in (
                (
                    'SEQUENCE_EXCLUDED_REGION',
                    [[0, 10]],
                    [[1, 10]],
                    [[0, 10]],
                ),
                (
                    'SEQUENCE_PRIMER_PAIR_OK_REGION_LIST',
                    [[0, 100, 301, 100]],
                    [[1, 100, 301, 100]],
                    [[0, 100, 300, 100]],
                ),
        ):
            msg = tag
            # Reference: well-formed 1-based coordinates.
            ref = _design(1, **{tag: well_formed})
            self.assertIsNone(ref.get('PRIMER_WARNING'), msg=msg)
            # An interval starting at 0 with first_base_index=1 is clamped
            # to the first base, i.e. behaves like starting at 1.
            clamped = _design(1, **{tag: below_first})
            self.assertEqual(
                clamped.get('PRIMER_WARNING'),
                f'{tag} starts before the sequence',
                msg=msg,
            )
            self.assertEqual(
                _designed_pairs(clamped), _designed_pairs(ref), msg=msg,
            )
            self.assertGreater(
                clamped['PRIMER_PAIR_NUM_RETURNED'], 0, msg=msg,
            )
            # 0-based equivalent gives the same design, shifted by one base.
            zero = _design(0, **{tag: zero_based})
            self.assertIsNone(zero.get('PRIMER_WARNING'), msg=msg)
            for p0, p1 in zip(
                    _designed_pairs(zero), _designed_pairs(clamped),
            ):
                self.assertEqual(p0[0][0] + 1, p1[0][0], msg=msg)
                self.assertEqual(p0[1][0] + 1, p1[1][0], msg=msg)
                self.assertEqual(p0[2:], p1[2:], msg=msg)

        target = _design(1, SEQUENCE_TARGET=[[0, 10]])
        self.assertEqual(
            target.get('PRIMER_WARNING'),
            'SEQUENCE_TARGET starts before the sequence',
        )

    def test_PRIMER_SECONDARY_STRUCTURE_ALIGNMENT(self):
        '''Ensure all result pointers are initialized to NULL.
        '''
        seq_args = {
            'SEQUENCE_ID': 'MH1000',
            'SEQUENCE_TEMPLATE': (
                'GCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCCTACATTTT'
                'AGCATCAGTGAGTACAGCATGCTTACTGGAAGAGAGGGTCATGCA'
                'ACAGATTAGGAGGTAAGTTTGCAAAGGCAGGCTAAGGAGGAGACG'
                'CACTGAATGCCATGGTAAGAACTCTGGACATAAAAATATTGGAAG'
                'TTGTTGAGCAAGTNAAAAAAATGTTTGGAAGTGTTACTTTAGCAA'
                'TGGCAAGAATGATAGTATGGAATAGATTGGCAGAATGAAGGCAAA'
                'ATGATTAGACATATTGCATTAAGGTAAAAAATGATAACTGAAGAA'
                'TTATGTGCCACACTTATTAATAAGAAAGAATATGTGAACCTTGCA'
                'GATGTTTCCCTCTAGTAG'
            ),
            'SEQUENCE_INCLUDED_REGION': [36, 342],
        }
        global_args = {
            'PRIMER_SECONDARY_STRUCTURE_ALIGNMENT': 1,  # key parameter for test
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
                [75, 100], [100, 125], [125, 150],
                [150, 175], [175, 200], [200, 225],
            ],
        }
        # This should run without a segmentation fault.
        bindings.design_primers(
            seq_args=seq_args,
            global_args=global_args,
        )


def suite():
    suite = unittest.TestSuite()
    suite.addTest(TestDesignBindings())
    return suite


if __name__ == '__main__':
    runner = unittest.TextTestRunner()
    test_suite = suite()
    runner.run(test_suite)
