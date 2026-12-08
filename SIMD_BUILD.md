# SIMD build selection

`configure` picks the SIMD mode at configure time. There is no runtime dispatch.

Requirement: `configure.ac` reads the upstream `../utility/structures` directory, which sits beside `changa/` in the ChaNGa source tree. This repo does not include it, matching the pristine fork. It is only needed to build and test, not to run on a cluster. Test builds need a `utility/` tree next to `changa/`, for example copied from an upstream checkout.

No extra files are needed beyond the autotools inputs in this repo.

| `--enable-arch` | Target flags | Lanes (double / float) |
|---|---|---|
| `auto` (default) | ARM target: `neon`; x86 host with AVX-512F/DQ: `avx512`; x86 host with AVX2: `avx2`; x86 host with AVX: `avx`; otherwise error | host-dependent |
| `native` | x86: `-march=native -mprefer-vector-width=512`; non-x86 target: resolves to `neon` | widest the host supports |
| `avx512` | `-march=native -mavx512f -mavx512dq -mprefer-vector-width=512` | 8 / 16 |
| `avx2` | `-march=native -mno-avx512f -mavx2` | 4 / 8 |
| `avx` | `-march=native -mno-avx512f -mno-avx2 -mavx` (AVX only, no AVX2) | 4 / 8 |
| `sse2` | `-march=native -mno-avx` | 2 / 4 |
| `neon` | AArch64 `-march=armv8-a`; ARMv7 `-march=armv7-a -mfpu=neon` | AArch64 2 / 4; ARMv7 no double SIMD, 4 float |

`--enable-neon` is an alias for `--enable-arch=neon`. It stops configure with an error if the target lacks NEON, and it conflicts with any other explicit `--enable-arch` value.

- `auto` probes for C++17 `std::experimental::simd` (with `-std=c++17`), then
  picks the best available path in this order: `neon` on an ARM target; `avx512`
  on an x86 host with AVX-512F and AVX-512DQ; `avx2` on an x86 host with AVX2;
  `avx` on an x86 host with AVX. If none applies, configure stops with a message
  naming the missing feature.
- Explicit modes never silently downgrade. An explicit x86 mode the build host
  CPU cannot run, such as `avx512` on a CPU without AVX-512F/DQ, stops configure
  with an error that names the missing requirement. `none` and other unknown
  names are also errors.
- SSE2 is never picked automatically; request it with `--enable-arch=sse2`.
  Float is never chosen automatically.
- The target family comes from the compiler's predefined macros, so cross
  builds are classified by their target, not the host.
- `cxx_std` is `c++17`. A compiler without C++17 cannot build any mode, so
  explicit modes stop configure with an error too.
- The legacy Charm intrinsics modes (`legacy-sse2`, `legacy-avx`) and the
  deprecated `--enable-sse2` and `--enable-avx` flags were removed. Older
  releases hold that code for anyone who needs it. An unknown `--enable-arch`
  value, including the removed `legacy-*` names, is an error.
- `--enable-float` adds `-DCOSMO_FLOAT`. Opt-in only.
- Regeneration is automatic. Editing `configure.ac` reruns autoconf and
  autoheader, editing `configure` reruns `config.status --recheck`, and
  editing `Makefile.in` or `config.h.in` reruns `config.status`. Needs
  autoconf 2.70 or newer.
- `-ffp-contract=off` is always set. It keeps `a*b+c` unfused, so output
  stays bit-exact with the fork, which uses no FMA.
- The probe prints `auto: selected SIMD mode is ...` during configure, then the
  width it measured: `SIMD width for --enable-arch=...: double N lanes, float M
  lanes`. The final summary repeats the chosen mode, width, and block.
- `--enable-simd-block=N` sets how many SIMD vectors one term pass covers in
  `termBatchSoA` (`CHANGA_SIMD_BLOCK_MULT`). `auto` (default) uses 8, or the
  largest allowed value if that is smaller. Other allowed values are the powers
  of two up to the limit for the probed width. The limit is the largest power
  of two `N` where `10 * N * vector_bytes <= budget`, with `vector_bytes` the
  wider of the double and float vectors. `termBatchSoA` keeps 10 block-sized
  stack arrays. At this width (AVX, 32-byte vectors) the allowed values are 1 to
  64 at the default budget. Wider vectors allow fewer vectors per block, and
  narrower ones allow more.
- `--enable-simd-budget=BYTES` sets the term-stack budget (`CHANGA_SIMD_BLOCK_BUDGET`).
  configure probes the L1 data cache from sysfs (then `getconf`, then a 32 KiB
  fallback). The default is the smaller of 32 KiB (the fixed size of our internal
  term structure) and the probed L1d. The value must be at least 10 SIMD vectors and
  at most the probed L1d. Anything else is rejected with the allowed range. configure
  prints the L1d, budget, and allowed block values. `gravity.h` has no default and
  stops with `#error` if configure did not pass the budget.

Examples:

```sh
./configure                          # auto
./configure --enable-arch=native     # widest the host supports
./configure --enable-arch=sse2       # override: SSE2 double
./configure --enable-arch=avx --enable-float
```

Kernel selection: every mode compiles the native `std::experimental::simd`
kernels in `gravity.h` and `SSEdefs.h`. The modes differ only in the `-march`
flags, so the lane count comes from `native_simd`.

Charm++ prerequisites: a Charm++ build with `charmc`. All modes need a C++17
compiler that provides `<experimental/simd>` (GCC 11 or newer). `charmc` hardcodes `-std=gnu++11` in
`OPTS_CXX`, so `Makefile.in` passes the standard again through
`-c++-option -std=$(cxx_std)`, which is applied after `OPTS_CXX`.
`MapStructures.h` no longer has `using namespace std;`, because
`std::byte` clashes with Charm's global `byte` typedef in `liveViz0.h`.
