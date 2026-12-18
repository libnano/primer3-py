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
tests.conftest
~~~~~~~~~~~~~~

Builds the Primer3 programs that `tests/wrappers.py` runs to check the
bindings. The package itself does not install them.
'''
import os
import subprocess
import sys
import warnings

from .wrappers import (
    BINARY_EXT,
    LIBPRIMER3_PATH,
)

PROGRAMS = ['oligotm', 'ntthal', 'primer3_core']


def pytest_sessionstart(session):
    targets = [f'{name}{BINARY_EXT}' for name in PROGRAMS]
    if sys.platform == 'win32':
        cmd = ['mingw32-make', *targets, 'TESTOPTS=--windows']
    else:
        cmd = ['make', *targets]
    # Always run make: it rebuilds the programs when the Primer3 sources
    # changed, for example after updating the submodule, and does nothing
    # otherwise
    try:
        result = subprocess.run(cmd, cwd=LIBPRIMER3_PATH)
    except FileNotFoundError:
        if all(
            os.path.isfile(os.path.join(LIBPRIMER3_PATH, fn))
            for fn in targets
        ):
            warnings.warn(
                f'{cmd[0]} not found; the tests use the Primer3 programs in '
                f'{LIBPRIMER3_PATH}, which may be out of date',
            )
            return
        raise
    if result.returncode != 0:
        raise RuntimeError(
            f'Building the Primer3 programs for the tests failed: '
            f'{" ".join(cmd)} in {LIBPRIMER3_PATH}',
        )
