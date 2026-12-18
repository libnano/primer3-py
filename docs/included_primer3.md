# Included Primer3 library

**Primer3-py** builds its extension module from the Primer3 source code in the
git submodule `primer3/src/primer3`. The files are used as they are: changes to
Primer3 are made in the Primer3 repository, not here.

```{warning}
This is a development version. The submodule points to the branch
`primer3-py-integration` of [libnano/primer3](https://github.com/libnano/primer3),
which is the Primer3 `main` branch (3.0 in development) plus the changes below,
which are not part of Primer3 yet.
```

| Branch | Change | Used for |
| --- | --- | --- |
| `feat/read-boulder-from-string` | `read_boulder_record_from_string()` reads a record from memory | Passing the design arguments |
| `feat/seq-lib-api` | Public functions to build a `seq_lib` in memory | `misprime_lib` and `mishyb_lib` |
| `feat/print-boulder-callback` | `p3_output_record()` passes each output value to a callback | The result dictionary |
| `fix/msvc-constant-initializers` | The default thermodynamic tables are initialized with constant expressions; `masker.c` and `thal.c` build without `<unistd.h>` | Building with the Microsoft compiler |
| `fix/thread-safe-thal-and-oligotm` | `thal()` and the Owczarzy Tm use no static variables, and `thal()` reads the trace variables once per call | Calculations in threads |
| `fix/seqtm-nn-max-len` | `seqtm()` uses the nearest-neighbor formula up to `nn_max_len`, also above 36 bases | `calc_tm` up to `max_nn_length` |

## What is compiled

The extension module compiles the library files of Primer3 (see
`LIBPRIMER3_FPS` in `setup.py`), with no changes or additional C files. The
package does not install the Primer3 programs; `tests/conftest.py` builds
`primer3_core`, `ntthal` and `oligotm` for the tests that compare with them.

## Updating Primer3

```bash
$ git -C primer3/src/primer3 fetch
$ git -C primer3/src/primer3 checkout <commit>
$ git add primer3/src/primer3
```

Then rebuild and run the tests. The structs `p3_thal_args_t` and
`p3_thal_results_t` in `primer3/thermoanalysis.pxd` repeat structs of Primer3's
`thal.h`, whose fields are also declared in `primer3/thermoanalysis.pxi`. If the
offset or size of a field differs, importing `primer3` fails.
