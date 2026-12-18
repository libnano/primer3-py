## primer3-py: simple oligo analysis and primer design

<a href="https://github.com/libnano/primer3-py/actions/workflows/test.yml" rel="actions">![Tests](https://github.com/libnano/primer3-py/actions/workflows/test.yml/badge.svg)</a>
<a href="https://github.com/libnano/primer3-py/actions/workflows/docs.yml" rel="docs">![Documentation](https://github.com/libnano/primer3-py/actions/workflows/docs.yml/badge.svg)</a>
<a href="https://github.com/libnano/primer3-py/actions/workflows/release.yml" rel="release">![Release](https://github.com/libnano/primer3-py/actions/workflows/release.yml/badge.svg)</a>
<a href="http://www.gnu.org/licenses/gpl-2.0.html" rel="license">![License](https://img.shields.io/pypi/l/primer3-py.png)</a>
<a href="https://pypi.python.org/pypi/primer3-py" rel="pypi">![PyPi](https://img.shields.io/pypi/v/primer3-py.png)</a>

**Primer3-py** is a Python-abstracted API for the popular Primer3 library. The
intention is to provide a simple and reliable interface for automated oligo
analysis and design.

Routine oligo analysis is simple:

```python
>>> import primer3
>>> primer3.calc_tm('GTAAAACGACGGCCAGT')
54.695494691112515
>>> primer3.calc_hairpin('CCCCCATCCGATCAGGGGG')
ThermoResult(structure_found=True, tm=64.64, dg=-2970.46, dh=-36300.00, ds=-107.46)
```

... and `fast` (**~1000X** faster than traditional subprocess wrappers). In a
source checkout, `tests.wrappers` calls Primer3's programs, which running the
tests builds:

```python
In [1]: import primer3

In [2]: from tests import wrappers

In [3]: %timeit primer3.calc_tm('GTAAAACGACGGCCAGT')
100000 loops, best of 3: 4.74 us per loop

In [4]: %timeit wrappers.calc_tm('GTAAAACGACGGCCAGT')
100000 loops, best of 3: 5.78 ms per loop
```

**Primer3-py** also includes bindings for the Primer3 `primer design engine`
if you'd prefer to use an established pipeline. The IO parameters mirror those
of the original Primer3.

**Please note that while we provide bindings, we do not provide support for
the Primer3 design engine. Please contact the Primer3 dev team with your
questions: https://github.com/primer3-org/primer3**

A copy of the Primer3 design parameters manual can be found at:
[Primer3 manual](https://htmlpreview.github.io/?https://github.com/libnano/primer3/blob/primer3-py-integration/src/primer3_manual.htm)

## Documentation

- [API Documentation](https://libnano.github.io/primer3-py)
- [Quick Start Guide](https://libnano.github.io/primer3-py/quickstart.html)
- [Development Guide](https://libnano.github.io/primer3-py/development.html)
- [Release Process](https://libnano.github.io/primer3-py/development.html#release-process)
