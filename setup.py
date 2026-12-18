#!/usr/bin/env python
# -*- coding: UTF-8 -*-
'''
=========================================================
Primer3-py: simple oligo analysis and primer design
=========================================================

**Primer3-py** is a collection of Python bindings for the popular Primer3 C
library, which is included as the git submodule ``primer3/src/primer3``.

See README.md and http://libnano.github.io/primer3-py for more information
and primer3_test.py for usage examples.

Installation
------------

**Primer3-py** has no external runtime library dependencies and should compile
easily on most Linux and MacOS systems that are running Python 3.9 - 3.15.
Windows compilation is also generally easy.

To install from PyPI::

  $ pip install primer3-py

To install from local source::

  $ git submodule update --init
  $ pip install .

For development installation (editable mode)::

  $ pip install -e .

To build distribution packages::

  $ python -m build

This will create both wheel and source distribution in the dist/ directory.
'''

import os
import sys
from os.path import join as pjoin
from os.path import relpath as rpath

from setuptools import (
    Extension,
    setup,
)
from setuptools.command import sdist
from setuptools.command.build_ext import build_ext as _build_ext

# Read long description from README.md
with open('README.md', encoding='utf-8') as fd:
    LONG_DESCRIPTION = fd.read()

WINDOWS_OS = sys.platform == 'win32'

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ Package paths ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

PACKAGE_PATH = os.path.abspath(os.path.dirname(__file__))
MODULE_PATH = pjoin(PACKAGE_PATH, 'primer3')
# The Primer3 repository (a git submodule) and its source directory
PRIMER3_PATH = pjoin(MODULE_PATH, 'src', 'primer3')
LIBPRIMER3_PATH = pjoin(PRIMER3_PATH, 'src')

if not os.path.isfile(pjoin(LIBPRIMER3_PATH, 'libprimer3.h')):
    raise SystemExit(
        'The Primer3 source code is missing. To get it, run\n'
        '    git submodule update --init',
    )

# Compiled into the extension module
LIBPRIMER3_FPS = [
    rpath(pjoin(LIBPRIMER3_PATH, fn), PACKAGE_PATH) for fn in (
        'dpal.c',
        'libprimer3.cc',
        'masker.c',
        'oligotm.c',
        'p3_seq_lib.c',
        'print_boulder.c',
        'read_boulder.c',
        'thal.c',
        'thal_draw.c',
        'thal_params.c',
        'thal_trace.c',
        'thal_util.c',
    )
]

# Relative to the package directory. The Primer3 programs and C sources are
# not installed: the package needs only the headers (see `includes()`) and
# the thermodynamic parameter files. The sources are in the sdist, also
# amplicontm.c (GPL-3), which only the Primer3 programs that the tests build
# use; it is not part of the extension module or the wheel.
PACKAGE_FPS = [
    '*.pxd',
    '*.pxi',
    '*.pyx',
    'p3helpers.h',
    'src/primer3/LICENSE',
    'src/primer3/src/*.h',
    'src/primer3/src/primer3_config/*',
]

PACKAGE_EXCLUDE_FPS = [
    '*.c',
    'src/primer3/README.md',
    'src/primer3/src/*.c',
    'src/primer3/src/*.cc',
    'src/primer3/src/*.txt',
    'src/primer3/src/Makefile',
    'src/primer3/src/amplicontm.h',
]

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ setuptools commands ~~~~~~~~~~~~~~~~~~~~~~~~~~ #


class CustomSdist(sdist.sdist):
    '''
    Custom sdist packager, ensures that the generated Cython file is not
    packaged.

    Installed and invoked internally by `setuptools`/`distutils`
    '''

    def run(self):
        # Remove the build Cython artifact
        try:
            os.remove(os.path.join(MODULE_PATH, 'thermoanalysis.c'))
        except FileNotFoundError:
            # support possibly not existing in CI
            pass
        super().run()


class CustomBuildExt(_build_ext):
    '''Compiles the C++ file of Primer3 with C++ options.'''

    def build_extensions(self):
        # libprimer3.cc is C++11, all other files are C. `extra_compile_args`
        # would pass the options to the C files too, so the C++ file is
        # compiled on its own with its options:
        # - gcc and clang: C++11
        # - Microsoft compiler: <iso646.h>, which defines the operators that
        #   Primer3 writes as words (`or`, `and`, `not`)
        cc_args = (
            ['/FIiso646.h'] if self.compiler.compiler_type == 'msvc' else
            ['-std=c++11']
        )
        compile_all = self.compiler.compile

        def compile(sources, *args, extra_postargs=None, **kwargs):
            cc_sources = [src for src in sources if src.endswith('.cc')]
            c_sources = [src for src in sources if not src.endswith('.cc')]
            objects = []
            if c_sources:
                objects += compile_all(
                    c_sources, *args, extra_postargs=extra_postargs, **kwargs,
                )
            if cc_sources:
                objects += compile_all(
                    cc_sources,
                    *args,
                    extra_postargs=[*(extra_postargs or []), *cc_args],
                    **kwargs,
                )
            return objects

        self.compiler.compile = compile
        try:
            super().build_extensions()
        finally:
            self.compiler.compile = compile_all


# ~~~~~~~~~~~~~~~~~~~~~~ Cython / C API extension setup ~~~~~~~~~~~~~~~~~~~~~ #

if WINDOWS_OS:
    EXTRA_COMPILE_ARGS = []
else:
    EXTRA_COMPILE_ARGS = [
        '-Wno-error=declaration-after-statement',
        '-Wno-unused-function',
    ]

cython_extensions = [
    Extension(
        'primer3.p3helpers',
        sources=[pjoin('primer3', 'p3helpers.pyx')],
        include_dirs=[MODULE_PATH],
        extra_compile_args=EXTRA_COMPILE_ARGS,
    ),
    Extension(
        'primer3.thermoanalysis',
        sources=(
            [pjoin('primer3', 'thermoanalysis.pyx')] + LIBPRIMER3_FPS
        ),
        include_dirs=[LIBPRIMER3_PATH],
        extra_compile_args=EXTRA_COMPILE_ARGS,
    ),
]

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #


def try_cythonize(extension_list, *args, **kwargs):
    '''
    Light cythonize wrapper
    '''
    try:
        from Cython.Build import cythonize
    except (ImportError, ModuleNotFoundError):
        def cythonize(x, **kwargs):
            return x

    cython_compiler_directives = dict(
        # always_allow_keywords=False,
        # boundscheck=False,
        # embedsignature=False,
        # initializedcheck=False,
        # wraparound=False,
        language_level='3',
        c_string_encoding='utf-8',
    )

    return cythonize(
        extension_list,
        compiler_directives=cython_compiler_directives,
    )


setup(
    # Note: We intentionally ignore setuptools warnings about undeclared
    # packages in primer3/src/primer3/ and its subdirectories. These
    # directories contain C source code, headers, and configuration files -
    # they are not meant to be Python packages despite being potentially
    # importable by Python's rules. They are correctly handled as package
    # data via package_data.
    packages=['primer3'],
    ext_modules=try_cythonize(cython_extensions),
    package_data={'primer3': PACKAGE_FPS},
    # MANIFEST.in adds the sources for the sdist; setuptools would install
    # them too
    exclude_package_data={'primer3': PACKAGE_EXCLUDE_FPS},
    cmdclass={
        'sdist': CustomSdist,
        'build_ext': CustomBuildExt,
    },
    install_requires=[],
    zip_safe=False,
    # Build configuration
    options={
        'build': {
            'build_base': 'build',
        },
    },
)
