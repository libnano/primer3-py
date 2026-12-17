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
| `fix/msvc-constant-initializers` | The default thermodynamic tables are initialized with constant expressions | Building with the Microsoft compiler |

## Files of primer3-py

Two small files in `primer3/src` adapt the build:

- `oligotm_long.c` compiles Primer3's `oligotm.c` with a higher length limit.
  Primer3 calculates nearest-neighbor Tm values for up to 36 bases, `calc_tm`
  for up to `max_nn_length` bases (60 by default). The limit for designed
  primers stays 36 bases.
- `windows/unistd.h` is an empty file. `masker.c` includes this header, which
  the Microsoft compiler does not have.

## Updating Primer3

```bash
$ git -C primer3/src/primer3 fetch
$ git -C primer3/src/primer3 checkout <commit>
$ git add primer3/src/primer3
```

Then rebuild and run the tests. The structs `p3_thal_args_t` and
`p3_thal_results_t` in `primer3/thermoanalysis.pxd` repeat structs of Primer3's
`thal.h`. If their sizes differ, importing `primer3` fails; check also the order
of their fields.
