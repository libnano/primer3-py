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
tests.test_primer3_inputs
~~~~~~~~~~~~~~~~~~~~~~~~~

Compares the bindings with Primer3 on the test files of the Primer3 submodule
(``primer3/src/primer3/test``):

- Every record of every input that Primer3's ``p3test.pl`` runs is designed
  with ``primer3_core`` and with :func:`primer3.bindings.design_primers`, and
  all output tags must agree.
- The melting temperatures of ``oligotm.txt``, which Primer3's
  ``oligotm_test.pl`` checks, must be returned by
  :func:`primer3.bindings.calc_tm`.

The sdist does not contain Primer3's test files; there the tests are skipped.
By default the design test leaves out the inputs that ``p3test.pl --fast``
leaves out, and runs only the first records of a few inputs whose records
take seconds each. Set ``PRIMER3_PY_FULL_TESTS=1`` to run every record (about
3 minutes).

'''
import contextlib
import io
import os
import os.path as op
import re
import subprocess
import unittest
from concurrent.futures import ThreadPoolExecutor
from typing import (
    Any,
    Optional,
)

from primer3 import (  # type: ignore
    argdefaults,
    bindings,
    thermoanalysis,
)

from .wrappers import (
    BINARY_EXT,
    LIBPRIMER3_PATH,
)

PRIMER3_DIR = op.dirname(LIBPRIMER3_PATH)
PRIMER3_TEST_DIR = op.join(PRIMER3_DIR, 'test')
PRIMER3_CORE = op.join(LIBPRIMER3_PATH, f'primer3_core{BINARY_EXT}')

# The inputs that `p3test.pl --fast` skips, because they take long
SLOW_TESTS = {
    'primer1_th',
    'primer_lib_amb_codes',
    'primer_mispriming_th',
    'primer_new_tasks_th',
    'primer_obj_fn',
    'primer_thermod_align',
    'th-w-other-tasks',
}

# Inputs whose records take seconds each; without PRIMER3_PY_FULL_TESTS only
# their first records run
LONG_TESTS = {'primer_masker', 'primer_new_tasks', 'primer_ok_regions2'}
LONG_TESTS_RECORDS = 2

# Tags that only control files that primer3_core writes, or comments
IGNORED_INPUT_TAGS = {'P3_COMMENT', 'P3_FILE_FLAG'}

# Tags that hold a path
PATH_TAGS = {
    'PRIMER_INTERNAL_MISHYB_LIBRARY',
    'PRIMER_MASK_KMERLIST_PATH',
    'PRIMER_MISPRIMING_LIBRARY',
    'PRIMER_THERMODYNAMIC_PARAMETERS_PATH',
}

# Interval lists that primer3_core extends when the tag is repeated, with the
# separator of their intervals. SEQUENCE_EXCLUDED_REGION is in
# argdefaults.TAGS_APPEND.
INTERVAL_LIST_TAGS = {
    'SEQUENCE_INTERNAL_EXCLUDED_REGION': ' ',
    'SEQUENCE_PRIMER_PAIR_OK_REGION_LIST': ';',
    'SEQUENCE_TARGET': ' ',
}

# The tests that p3test.pl runs in their *_list_tmp directory
LIST_TESTS = {'primer', 'primer1', 'primer1_th', 'th-w-other-tasks'}

# Tags that only the bindings return, built from the other tags
BINDINGS_ONLY_TAGS = {
    'PRIMER_INTERNAL',
    'PRIMER_LEFT',
    'PRIMER_PAIR',
    'PRIMER_RIGHT',
}


def _p3test_tests() -> list[str]:
    '''
    Returns:
        the names in ``@TESTS`` of Primer3's ``p3test.pl``

    '''
    with open(op.join(PRIMER3_TEST_DIR, 'p3test.pl')) as fd:
        script = fd.read()
    match = re.search(r'my\s+@TESTS\s*=\s*\((.*?)\);', script, re.S)
    assert match, 'No @TESTS in p3test.pl'
    return re.findall(r"'([^']+)'", match.group(1))


def _settings_file(test: str) -> Optional[str]:
    '''
    Args:
        test: name of a test of ``p3test.pl``

    Returns:
        the settings file that ``p3test.pl`` passes to primer3_core for the
        test, relative to Primer3's test directory, or None

    '''
    if test == 'th-w-other-tasks':
        return 'th-w-other-tasks-settings.txt'
    if test.endswith('_settings'):
        return op.join('..', 'settings_files', f'{test}.txt')
    if '_load_set' in test:
        return f'{test}.set'
    return None


def _read_settings(path: str) -> list[tuple[str, str]]:
    '''
    Args:
        path: Primer3 settings file

    Returns:
        the tags that primer3_core reads from the settings file: those that
        begin with ``PRIMER_``

    '''
    with open(path, errors='replace') as fd:
        lines = fd.read().splitlines()
    return [
        tuple(line.split('=', 1))  # type: ignore
        for line in lines
        if line.startswith('PRIMER_') and '=' in line
    ]


def _read_records(path: str) -> list[list[tuple[str, str]]]:
    '''
    Args:
        path: Boulder-IO input file

    Returns:
        the tags of each record in the order of the file

    '''
    with open(path, errors='replace') as fd:
        text = fd.read()
    records = []
    for chunk in re.split(r'(?m)^=\s*$\n?', text):
        lines = [line for line in chunk.split('\n') if line]
        if not lines:
            continue
        assert all('=' in line for line in lines), f'{path}: {lines}'
        records.append([
            tuple(line.split('=', 1)) for line in lines  # type: ignore
        ])
    return records


def _prepare_record(
        test: str,
        settings_tags: list[tuple[str, str]],
        record: list[tuple[str, str]],
) -> list[tuple[str, str]]:
    '''
    The bindings take one record, so the tags of the settings file go into
    the record, as far as the record does not set them. (``primer3_core``
    reads a settings file before the record, which differs where tags
    interact: ``PRIMER_TASK`` from the file is overridden by the
    ``PRIMER_PICK_*`` tags of the record, but within one record it is applied
    after them.)

    Args:
        test: name of a test of ``p3test.pl``
        settings_tags: tags of the settings file of the test
        record: tags of one record

    Returns:
        the input for primer3_core and the bindings

    '''
    record_tags = [(k, v) for k, v in record if k not in IGNORED_INPUT_TAGS]
    record_keys = {k for k, _ in record_tags}
    tags = [(k, v) for k, v in settings_tags if k not in record_keys]
    tags += record_tags
    # primer3_core looks for the k-mer lists in ../kmer_lists/ if no path is
    # set; the bindings need it
    tag_dict = dict(tags)
    if (
        tag_dict.get('PRIMER_MASK_TEMPLATE') == '1' and
        not tag_dict.get('PRIMER_MASK_KMERLIST_PATH')
    ):
        tags.append(('PRIMER_MASK_KMERLIST_PATH', '../kmer_lists/'))
    # p3test.pl runs the tests that write primer lists in their own
    # directory, one level below the test directory
    base_dir = PRIMER3_TEST_DIR
    if test in LIST_TESTS:
        base_dir = op.join(PRIMER3_TEST_DIR, f'{test}_list_tmp')
    return [
        (k, op.normpath(op.join(base_dir, v)))
        if k in PATH_TAGS and v and not op.isabs(v) else (k, v)
        for k, v in tags
    ]


def _run_primer3_core(tags: list[tuple[str, str]]) -> dict[str, str]:
    '''
    Args:
        tags: input tags of one record

    Returns:
        the tags that primer3_core prints after the input tags

    '''
    in_str = ''.join(f'{k}={v}\n' for k, v in tags) + '=\n'
    proc = subprocess.run(
        [PRIMER3_CORE],
        input=in_str,
        capture_output=True,
        text=True,
        cwd=PRIMER3_TEST_DIR,
    )
    # primer3_core echoes the input tags, then prints the output tags
    out_lines = proc.stdout.split('\n')[len(tags):]
    return dict(
        line.split('=', 1)  # type: ignore
        for line in out_lines
        if '=' in line and line != '='
    )


def _run_bindings(
        tags: list[tuple[str, str]],
) -> tuple[Optional[dict[str, Any]], Optional[str]]:
    '''
    Args:
        tags: input tags of one record

    Returns:
        the design output, or None and the error message

    '''
    args: dict[str, Any] = {}
    for k, v in tags:
        if k in argdefaults.TAGS_APPEND:
            # The bindings take a list with the value of each line
            args.setdefault(k, []).append(v)
        elif k in INTERVAL_LIST_TAGS and args.get(k):
            # primer3_core adds the intervals of a repeated tag to the list
            args[k] = INTERVAL_LIST_TAGS[k].join((args[k], v))
        else:
            args[k] = v
    seq_args = {k: v for k, v in args.items() if k.startswith('SEQUENCE_')}
    global_args = {
        k: v for k, v in args.items() if not k.startswith('SEQUENCE_')
    }
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            result = bindings.design_primers(seq_args, global_args)
    except (OSError, ValueError) as exc:
        return None, str(exc)
    return result, None


def _same_value(value: Any, printed: str) -> bool:
    '''
    Args:
        value: value of a tag in the output of the bindings
        printed: value of the tag in the output of primer3_core

    Returns:
        True if ``value`` printed as primer3_core prints it gives ``printed``.
        primer3_core rounds numbers, so a number may differ by half of the
        last printed digit.

    '''
    if isinstance(value, str):
        return value == printed
    if isinstance(value, bool):
        return False
    if isinstance(value, int):
        return str(value) == printed
    if isinstance(value, list):
        return ','.join(map(str, value)) == printed
    if isinstance(value, tuple):
        first, rest = (
            printed.split(', ', 1) if ', ' in printed else (printed, '')
        )
        return _same_value(value[0], first) and value[1] == rest
    decimals = len(printed.split('.')[1]) if '.' in printed else 0
    return abs(value - float(printed)) <= 0.51 * 10**-decimals


def _differences(
        result: dict[str, Any],
        core: dict[str, str],
) -> list[tuple[str, Optional[str], Any]]:
    '''
    Args:
        result: design output of the bindings
        core: output tags of primer3_core

    Returns:
        the tags that are missing on one side or differ, with both values

    '''
    result = {
        k: v for k, v in result.items() if k not in BINDINGS_ONLY_TAGS
    }
    return [
        (k, core.get(k), result.get(k))
        for k in sorted(set(core) | set(result))
        if k not in core or k not in result or
        not _same_value(result[k], core[k])
    ]


@unittest.skipUnless(
    op.isdir(PRIMER3_TEST_DIR),
    'the test files of the Primer3 submodule are not available',
)
class TestPrimer3Inputs(unittest.TestCase):

    def test_design_matches_primer3_core(self) -> None:
        '''Every record of the inputs of Primer3's p3test.pl gives the same
        output tags with the bindings as with primer3_core
        '''
        run_slow = os.environ.get('PRIMER3_PY_FULL_TESTS') == '1'
        jobs = []
        for test in _p3test_tests():
            # `*_formatted` tests use the same input as the test without
            # the suffix, with the human-readable output
            if test.endswith('_formatted'):
                continue
            if test in SLOW_TESTS and not run_slow:
                continue
            settings = _settings_file(test)
            settings_tags = (
                _read_settings(op.join(PRIMER3_TEST_DIR, settings))
                if settings else []
            )
            input_path = op.join(PRIMER3_TEST_DIR, f'{test}_input')
            records = _read_records(input_path)
            if test in LONG_TESTS and not run_slow:
                records = records[:LONG_TESTS_RECORDS]
            for index, record in enumerate(records):
                jobs.append((
                    test,
                    index,
                    _prepare_record(test, settings_tags, record),
                ))
        self.assertGreater(len(jobs), 0)

        # primer3_core runs in other processes; the bindings run here
        with ThreadPoolExecutor(max_workers=os.cpu_count()) as pool:
            core_outputs = list(
                pool.map(
                    lambda job: _run_primer3_core(job[2]),
                    jobs,
                ),
            )

        failures = []
        for (test, index, tags), core in zip(jobs, core_outputs):
            where = f'{test} record {index + 1}'
            result, error = _run_bindings(tags)
            if error is not None:
                if core.get('PRIMER_ERROR') != error:
                    failures.append(
                        f'{where}: bindings raised {error!r}, primer3_core '
                        f'printed PRIMER_ERROR={core.get("PRIMER_ERROR")!r}',
                    )
                continue
            assert result is not None
            if 'PRIMER_ERROR' in core:
                failures.append(
                    f'{where}: bindings gave a result, primer3_core printed '
                    f'PRIMER_ERROR={core["PRIMER_ERROR"]!r}',
                )
                continue
            differences = _differences(result, core)
            if differences:
                failures.append(
                    f'{where}: {len(differences)} tags differ '
                    f'(tag, primer3_core, bindings): {differences[:5]}',
                )
        self.assertEqual(
            failures,
            [],
            msg=f'{len(failures)} of {len(jobs)} records differ',
        )

    def test_oligotm_table(self) -> None:
        '''calc_tm returns the melting temperatures of Primer3's oligotm.txt,
        which oligotm_test.pl checks for the oligotm program
        '''
        with open(op.join(PRIMER3_TEST_DIR, 'oligotm.txt')) as fd:
            rows = [line.split('\t') for line in fd.read().splitlines()[1:]]
        self.assertGreater(len(rows), 0)
        # The columns hold the numbers of oligotm's -tp and -sc options
        ta = thermoanalysis.ThermoAnalysis
        tm_methods = {v: k for k, v in ta.tm_methods_dict.items()}
        salt_corrections = {
            v: k for k, v in ta.salt_correction_methods_dict.items()
        }
        for seq, tm_method, salt_correction, mv, dv, dntp, tm in rows:
            with self.subTest(
                seq=seq,
                tm_method=tm_method,
                salt_correction=salt_correction,
            ):
                result = bindings.calc_tm(
                    seq,
                    mv_conc=float(mv),
                    dv_conc=float(dv),
                    dntp_conc=float(dntp),
                    tm_method=tm_methods[int(tm_method)],
                    salt_corrections_method=salt_corrections[
                        int(salt_correction)
                    ],
                )
                # oligotm_test.pl compares with the same tolerance
                self.assertAlmostEqual(result, float(tm), delta=1e-5)


if __name__ == '__main__':
    unittest.main(verbosity=2)
