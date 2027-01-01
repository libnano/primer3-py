# Included Primer3 library

**Primer3-py** builds its extension module from the Primer3 source code in the
git submodule `primer3/src/primer3`. The files are used as they are: changes to
Primer3 are made in the Primer3 repository, not here.

```{warning}
This is a development version. The submodule points to a commit of the `main`
branch of [primer3-org/primer3](https://github.com/primer3-org/primer3), which
is Primer3 3.0 in development.
```

## What is compiled

The extension module compiles the library files of Primer3 (see
`LIBPRIMER3_FPS` in `setup.py`), with no changes or additional C files. The
package does not install the Primer3 programs; `tests/conftest.py` builds
`primer3_core`, `ntthal` and `oligotm` for the tests that compare with them.

The files are compiled with `P3_THREADS`, which gives each thread its own copy
of Primer3's static variables. `design_primers` can therefore run in several
threads at the same time.

## The interface

`design_primers` sets the arguments as tags with `p3_set_tag()`, runs the design
with `p3_run_record()` and gets the output tags from `p3_output_tags()`, as
`primer3_core` does. Primer3's `interface_changes.md` describes these functions.

## Updating Primer3

```bash
$ git -C primer3/src/primer3 fetch
$ git -C primer3/src/primer3 checkout <commit>
$ git add primer3/src/primer3
```

Then rebuild and run the tests. The struct `p3_thal_args_t` in
`primer3/thermoanalysis.pxd` repeats `thal_args` of Primer3's `thal.h`, whose
fields are also declared in `primer3/thermoanalysis.pxi`. If the offset or size
of a field differs, importing `primer3` fails.
