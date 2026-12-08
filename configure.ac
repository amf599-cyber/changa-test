#                                               -*- Autoconf -*-
# Process this file with autoconf to produce a configure script.

AC_PREREQ(2.59)
AC_INIT([ChaNGa], [3.5], [changa-users@u.washington.edu])
AC_DEFINE([NBODY_PACKAGE_VERSION], [3.5], [ChaNGa package version])
AC_CONFIG_SRCDIR([Reductions.h])

# Remove the cache from a previous configure run so stale settings never carry over.
rm -f config.cache config.log

# Save the user-provided flags
# NOTE: This must be done _before_ the Charm scripts are imported
#       as they provide their own values for these flags.
AC_SUBST([USER_CPPFLAGS], $CPPFLAGS)
AC_SUBST([USER_CFLAGS], $CFLAGS)
AC_SUBST([USER_CXXFLAGS], $CXXFLAGS)
AC_SUBST([USER_LDFLAGS], $LDFLAGS)

if test "x$STRUCT_DIR" = "x"; then
	STRUCT_DIR=$srcdir/../utility/structures
fi
AC_SUBST([STRUCT_DIR])

AC_CONFIG_HEADER([config.h $STRUCT_DIR/config.h])

AC_ARG_VAR([CHARMC], "Charm compiler")
# Checks for programs.
AC_PATH_PROG([CHARMC], [charmc], [no], [$CHARM_DIR/bin:$PATH:../charm/bin:../../charm/bin])

if test "$CHARMC" = "no" ; then
   AC_MSG_WARN([Cannnot locate charmc])
   AC_MSG_WARN([Try setting your CHARM_DIR environment variable to point at the charm source directory])
   exit
fi

# Make sure git is available
AC_CHECK_PROG(HAVE_GIT,[git],[yes],[no])
test "$HAVE_GIT" == "no" && AC_MSG_ERROR([git not found])

# Prerequisites for this build (SIMD layer in SSEdefs.h, gravity in gravity.h):
#   - Charm++ at least MINIMUM_CHARM_VERSION (charmc from CHARM_DIR or PATH)
#   - A C++17 compiler (-std=c++17) that ships <experimental/simd>:
#     GCC >= 11 or Clang with libstdc++ >= 11
#   - No Charm SIMD intrinsics are used; the arch selector reads compiler
#     macros only, so it works on x86-64 and AArch64 alike.
MINIMUM_CHARM_VERSION=60800
if test $($CHARMC -V | awk '{print $3}') -lt $MINIMUM_CHARM_VERSION; then
	AC_MSG_ERROR([[At least Charm++ $MINIMUM_CHARM_VERSION is required]])
fi

CHARM_PATH=${CHARMC%/bin/charmc}
CONV_CONFIG=${CHARM_PATH}/tmp/conv-config.sh
CHARMINC=${CHARM_PATH}/include
AC_SUBST([CHARM_PATH])
. ${CONV_CONFIG}
CXX=${CMK_SEQ_CXX}
CC=${CMK_SEQ_CC}
LD=${CMK_SEQ_LD}
LDXX=${CMK_SEQ_LDXX}
AC_SUBST([AR], [${CMK_AR}])
CPPFLAGS="$CPPFLAGS -I.."
AC_CHECK_FILE(../libs, [LDFLAGS="$LDFLAGS -L../libs"])
AC_SUBST([CMK_SMP], [${CMK_SMP}])
AC_PROG_CXX($CHARMC)

# Checks for header files.
AC_HEADER_STDC
AC_CHECK_HEADERS([sys/bittypes.h endian.h limits.h malloc.h stddef.h stdint.h stdlib.h string.h sys/param.h unistd.h values.h])
AC_CHECK_HEADER(netinet/in.h,,[MISSING_NETINET=yes])
if test "${MISSING_NETINET}" = "yes" ; then
   CPPFLAGS="$CPPFLAGS -I/usr/include"
fi

AC_CHECK_HEADERS([rpc/types.h])
AC_CHECK_HEADER([tirpc/netconfig.h],[HAVE_TIRPC=yes])
AC_CHECK_HEADER([rpc/xdr.h],,[MISSING_XDR=yes],
[#ifdef HAVE_RPC_TYPES_H
#include <rpc/types.h>
#endif
])
if test "${MISSING_XDR}" = "yes" -a "${HAVE_TIRPC}" = yes; then
   echo "XDR missing but TIRPC installed"
   CPPFLAGS="$CPPFLAGS -I/usr/include/tirpc"
   AC_SEARCH_LIBS([xdr_float], [xdr tirpc], [MISSING_XDR=no], [MISSING_XDR=yes])
else
   AC_SEARCH_LIBS([xdr_float], [xdr],,[MISSING_XDR=yes])
fi
if test "${MISSING_XDR}" = "yes" ; then
   echo "XDR missing, attempting to use xdr with package"
   if test -d $STRUCT_DIR/../xdr ; then
        ln -s $STRUCT_DIR/../xdr ./rpc
        (cd $STRUCT_DIR; ln -s ../xdr ./rpc)
        (cd $STRUCT_DIR/../xdr; make)
   else
	echo "Try downloading the xdr package and place it in the parent directory."
	echo "And do a make in ../xdr"
	exit
   fi
   CPPFLAGS="$CPPFLAGS -I."
   LDFLAGS="$LDFLAGS -L$STRUCT_DIR/../xdr"
fi

# Compiler-specific options
m4_include([compiler.ac])

# Language standard. C++17 is required for native std::experimental::simd.
AC_LANG_PUSH([C++])
AC_MSG_CHECKING([whether $CXX supports -std=c++17])
ac_saved_cxxflags="$CXXFLAGS"
CXXFLAGS="$CXXFLAGS -std=c++17"
AC_COMPILE_IFELSE([AC_LANG_PROGRAM([], [[
#if __cplusplus < 201703L
#error not C++17
#endif
]])], [have_cxx17=yes], [have_cxx17=no])
AC_MSG_RESULT([$have_cxx17])
CXXFLAGS="$ac_saved_cxxflags"
AC_LANG_POP([C++])
if test x$have_cxx17 = xyes; then cxx_std=c++17; else cxx_std=c++11; fi
AC_SUBST([CXX_STD],[$cxx_std])

# Probe the std::experimental::simd header (Parallelism TS v2). Explicit modes and
# auto both need it, so a missing header stops configure below.
AC_LANG_PUSH([C++])
AC_MSG_CHECKING([for <experimental/simd>])
ac_saved_cxxflags="$CXXFLAGS"
CXXFLAGS="$CXXFLAGS -std=c++17"
have_stdx_simd=no
if test x$have_cxx17 = xyes; then
AC_COMPILE_IFELSE([AC_LANG_PROGRAM([[#include <experimental/simd>]],
[[
  std::experimental::native_simd<float> v(1.0f);
  (void) v;
]])], [have_stdx_simd=yes])
fi
AC_MSG_RESULT([$have_stdx_simd])
CXXFLAGS="$ac_saved_cxxflags"
AC_LANG_POP([C++])

# Require dependency-generation flags
COMPILER_FLAG_REQUIRE([-MMD -MP -MF .dummy],[ChaNGa requires the dependency-generation flags '-MMD -MP -MF'])
rm -f .dummy

# Set compiler type
COMPILER_CHECK_VENDOR([g++],[GNU_COMPILER])
COMPILER_CHECK_VENDOR([intel],[INTEL_COMPILER])
COMPILER_CHECK_VENDOR([clang],[CLANG_COMPILER])

# Check if optimized debug builds are supported
# Only gcc supports -Og, currently
if test x"$GNU_COMPILER" = x"yes"; then
	OPT_DEBUG=-Og
else
	OPT_DEBUG=-O0
fi
AC_SUBST([OPT_DEBUG])

# @synopsis ARG_ENABLE(name, description, flag_var, val_if_enabled, default_val)
# @summary Wrapper around AC_ARG_ENABLE that does extra checking and automatic exporting
AC_DEFUN([ARG_ENABLE],
[dnl
	AC_ARG_ENABLE([$1], [AS_HELP_STRING([--enable-$1], [$2])],
	[case "$enableval" in
		  yes | no ) val=$enableval;;
		  *) AC_MSG_ERROR([invalid argument for '--enable-$1': $enableval]);;
	 esac],
	[val=$5])
	if test x$val = xyes; then $3=$4; else $3=""; fi
	AC_SUBST([$3])
])

# Select target CPU architecture (this determines the native SIMD vector width)
AC_ARG_ENABLE([arch], [AS_HELP_STRING([--enable-arch=MODE], [SIMD mode: auto (default: highest the build host supports: neon on ARM; avx512, then avx2, then avx on x86), native (x86 only: widest the host supports via -march=native), avx512 (AVX-512F/DQ, 16/8 lanes), avx2 (AVX2, 8/4 lanes), avx (AVX, 8/4 lanes), sse2 (4/2 lanes), neon (ARM NEON, 128-bit: 4/2 lanes on AArch64, 4/0 on ARMv7 where double SIMD is absent)])],
			  [arch=$enableval], [arch=auto])
AC_ARG_ENABLE([neon], [AS_HELP_STRING([--enable-neon], [same as --enable-arch=neon: require ARM NEON, and stop with an error if the target lacks it. Compatible with --enable-arch=auto.])],
			  [if test x$enableval = xyes; then
				if test -n "$enable_arch" && test x$enable_arch != xneon && test x$enable_arch != xauto; then
					AC_MSG_ERROR([--enable-neon conflicts with --enable-arch=$enable_arch])
				fi
				arch=neon
			  fi])
# Target family from the compiler's view of the target, so cross builds pick correctly.
AC_LANG_PUSH([C++])
AC_COMPILE_IFELSE([AC_LANG_PROGRAM([], [[
#if !(defined(__x86_64__) || defined(__i386__))
#error not x86
#endif
]])], [target_x86=yes], [target_x86=no])
AC_LANG_POP([C++])

# auto: ARM NEON when the target has it. Otherwise the widest x86 SIMD the host supports:
# AVX-512F/DQ, then AVX2, then AVX. SSE2 is never chosen automatically, and a host with none
# of these stops configure with a message. Float is never chosen automatically; use
# --enable-float for it.
if test x$arch = xauto; then
	if test x$have_stdx_simd = xno; then
		AC_MSG_ERROR([no usable SIMD path: the compiler lacks C++17 <experimental/simd>. Use a compiler with C++17 std::experimental::simd (GCC 11+ with libstdc++).])
	fi
	AC_LANG_PUSH([C++])
	ac_save_CXXFLAGS=$CXXFLAGS
	if test x$target_x86 = xno; then
		AC_COMPILE_IFELSE([AC_LANG_PROGRAM([], [[
#if !defined(__ARM_NEON)
#error no ARM NEON on this target
#endif
]])], [auto_isa=neon], [auto_isa=none])
	else
		# -march=native reflects the host CPU, as in the explicit x86 modes below.
		CXXFLAGS="$CXXFLAGS -march=native"
		AC_COMPILE_IFELSE([AC_LANG_PROGRAM([], [[
#if !(defined(__AVX512F__) && defined(__AVX512DQ__))
#error host lacks AVX-512F/DQ
#endif
]])], [auto_isa=avx512], [auto_isa=none])
		if test x$auto_isa = xnone; then
			AC_COMPILE_IFELSE([AC_LANG_PROGRAM([], [[
#if !defined(__AVX2__)
#error host lacks AVX2
#endif
]])], [auto_isa=avx2], [auto_isa=none])
		fi
		if test x$auto_isa = xnone; then
			AC_COMPILE_IFELSE([AC_LANG_PROGRAM([], [[
#if !defined(__AVX__)
#error host lacks AVX
#endif
]])], [auto_isa=avx], [auto_isa=none])
		fi
	fi
	CXXFLAGS=$ac_save_CXXFLAGS
	AC_LANG_POP([C++])
	if test x$auto_isa = xnone; then
		AC_MSG_ERROR([auto: no supported SIMD path on this target. ChaNGa's SIMD layer needs ARM NEON, or x86 AVX-512F/DQ, AVX2, or AVX. None was found on this build host, so configure stops here. Use a machine with one of these, or see SIMD_BUILD.md.])
	fi
	arch=$auto_isa
	AC_MSG_NOTICE([auto: selected SIMD mode is $arch])
fi

# -march=native and -mprefer-vector-width are x86 flags, so native on a non-x86 target means neon.
if test x$arch = xnative && test x$target_x86 = xno; then
	arch=neon
	AC_MSG_NOTICE([native: non-x86 target, using SIMD mode neon])
fi
# All remaining modes use std::experimental::simd.
if test x$have_stdx_simd = xno; then
	AC_MSG_ERROR([--enable-arch=$arch requires C++17 <experimental/simd> (GCC >= 11)])
fi
# neon: the target's own NEON flags. AArch64 has NEON built in, so -march=armv8-a is
# enough. 32-bit ARM needs ARMv7 NEON enabled explicitly. The probe makes the choice
# from the compiler's view of the target, so cross builds get the right flags.
if test x$arch = xneon; then
	AC_LANG_PUSH([C++])
	ac_save_CXXFLAGS=$CXXFLAGS
	AC_COMPILE_IFELSE([AC_LANG_PROGRAM([], [[
#if !defined(__ARM_NEON)
#error no ARM NEON on this target
#endif
#if !defined(__aarch64__)
#error not AArch64
#endif
]])], [neon_flags="-march=armv8-a"], [neon_flags=])
	if test x"$neon_flags" = x; then
		AC_COMPILE_IFELSE([AC_LANG_PROGRAM([], [[
#if !defined(__ARM_NEON)
#error no ARM NEON on this target
#endif
]])], [neon_flags="-march=armv7-a -mfpu=neon"], [AC_MSG_ERROR([--enable-arch=neon needs an ARM target with NEON, and this target has none. Use an x86 mode or --enable-arch=auto.])])
	fi
	CXXFLAGS=$ac_save_CXXFLAGS
	AC_LANG_POP([C++])
fi
# Explicit x86 modes must be built for an x86 target, and must match this host's ISA
# (checked with -march=native, which reflects the host CPU). Without the host check, a
# mode the CPU lacks would build and then die with SIGILL at run time.
# neon is checked by its own probe above.
case $arch in
	avx512 | avx2 | avx | sse2 | native )
		if test x$target_x86 = xno; then
			AC_MSG_ERROR([--enable-arch=$arch is an x86 mode, but this target is not x86. Use --enable-arch=neon or --enable-arch=auto on ARM.])
		fi
		case $arch in
			avx512 ) host_isa='defined(__AVX512F__) && defined(__AVX512DQ__)'; host_name=AVX-512F/DQ ;;
			avx2 ) host_isa='defined(__AVX2__)'; host_name=AVX2 ;;
			avx ) host_isa='defined(__AVX__)'; host_name=AVX ;;
			*) host_isa='defined(__SSE2__)'; host_name=SSE2 ;;
		esac
		AC_LANG_PUSH([C++])
		ac_save_CXXFLAGS=$CXXFLAGS
		CXXFLAGS="$CXXFLAGS -march=native"
		AC_COMPILE_IFELSE([AC_LANG_PROGRAM([], [[
#if !($host_isa)
#error host CPU lacks the ISA this mode requires
#endif
]])], [host_ok=yes], [host_ok=no])
		CXXFLAGS=$ac_save_CXXFLAGS
		AC_LANG_POP([C++])
		if test x$host_ok = xno; then
			AC_MSG_ERROR([--enable-arch=$arch needs $host_name, and this build host CPU does not have it, so the binary would fault at run time. Choose a mode this CPU supports, or use --enable-arch=auto.])
		fi
		;;
esac

#   native  : -march=native, widest vectors the host supports (512-bit preferred). x86 only;
#             on a non-x86 target it resolves to neon.
#   avx512  : AVX-512F/DQ, 512-bit vectors: 16 float lanes, 8 double lanes.
#   avx2    : AVX2 and FMA-capable CPUs, 256-bit vectors: 8 float lanes, 4 double lanes.
#             AVX-512 disabled.
#   avx     : AVX only (no AVX2, no AVX-512), 256-bit vectors: 8 float lanes, 4 double lanes.
#   sse2    : SSE2 width (128-bit): 4 float lanes, 2 double lanes. AVX and FMA disabled.
#   neon    : ARM NEON (128-bit). AArch64: -march=armv8-a, 4 float / 2 double lanes.
#             32-bit ARMv7: -march=armv7-a -mfpu=neon, 4 float lanes; NEON has no
#             double-precision SIMD there, so double uses scalar (1-lane) code.
#             The Charm build must use the same float ABI (hard or soft) as ChaNGa.
case $arch in
	sse2    ) TARGET_ARCH="-march=native -mno-avx -ffp-contract=off" ;;
	avx     ) TARGET_ARCH="-march=native -mno-avx512f -mno-avx2 -mavx -ffp-contract=off" ;;
	avx2    ) TARGET_ARCH="-march=native -mno-avx512f -mavx2 -ffp-contract=off" ;;
	avx512  ) TARGET_ARCH="-march=native -mavx512f -mavx512dq -mprefer-vector-width=512 -ffp-contract=off" ;;
	native  ) TARGET_ARCH="-march=native -mprefer-vector-width=512 -ffp-contract=off" ;;
	neon    ) TARGET_ARCH="$neon_flags -ffp-contract=off" ;;
	*       ) AC_MSG_ERROR([invalid argument for '--enable-arch': $arch (valid: auto, native, avx512, avx2, avx, sse2, neon)]) ;;
esac
AC_SUBST([TARGET_ARCH])

# Ask the compiler how many lanes native_simd gives under TARGET_ARCH. AC_COMPUTE_INT
# compiles only, so the probe also works when cross compiling.
AC_LANG_PUSH([C++])
ac_save_CXXFLAGS=$CXXFLAGS
CXXFLAGS="$CXXFLAGS $TARGET_ARCH -std=c++17"
AC_COMPUTE_INT([simd_lanes_double], [std::experimental::native_simd<double>::size()],
	[#include <experimental/simd>], [simd_lanes_double=0])
AC_COMPUTE_INT([simd_lanes_float], [std::experimental::native_simd<float>::size()],
	[#include <experimental/simd>], [simd_lanes_float=0])
CXXFLAGS=$ac_save_CXXFLAGS
AC_LANG_POP([C++])
AC_MSG_NOTICE([SIMD width for --enable-arch=$arch: double $simd_lanes_double lanes ($((simd_lanes_double*64)) bits), float $simd_lanes_float lanes ($((simd_lanes_float*32)) bits)])

# SIMD block: how many SIMD vectors one term pass in termBatchSoA covers. The largest
# allowed block is the biggest power of two whose 10 term arrays fit the budget at the
# probed width, so wider hardware allows larger blocks. gravity.h checks the same budget
# at compile time.
# SIMD block and term-stack budget. termBatchSoA keeps 10 block-sized arrays of SIMD
# vectors on the stack, and the budget caps that total. The default is 32 KiB (the fixed
# size of our internal term structure), reduced to the probed L1 data cache where that is
# smaller. --enable-simd-budget overrides it, within 10 vectors up to the probed L1 size.
simd_l1d=
simd_l1d_src=
for simd_cdir in /sys/devices/system/cpu/cpu0/cache/index*; do
	if test "$(cat $simd_cdir/level 2>/dev/null)" = 1 && test "$(cat $simd_cdir/type 2>/dev/null)" = Data; then
		simd_l1d_s=$(cat $simd_cdir/size 2>/dev/null)
		case $simd_l1d_s in
			*K) simd_l1d=$(( ${simd_l1d_s%K} * 1024 )); simd_l1d_src=sysfs ;;
		esac
	fi
done
if test -z "$simd_l1d"; then
	simd_l1d=$(getconf LEVEL1_DCACHE_SIZE 2>/dev/null)
	if test -n "$simd_l1d" && test -z "$(echo "$simd_l1d" | tr -d 0-9)" && test $simd_l1d -gt 0; then
		simd_l1d_src=getconf
	else
		simd_l1d=
	fi
fi
if test -z "$simd_l1d"; then
	simd_l1d=32768
	simd_l1d_src=fallback
fi
SIMD_BLOCK_BUDGET=32768
if test $simd_l1d -lt $SIMD_BLOCK_BUDGET; then SIMD_BLOCK_BUDGET=$simd_l1d; fi
AC_ARG_ENABLE([simd-budget], [AS_HELP_STRING([--enable-simd-budget=BYTES], [term-stack budget for termBatchSoA. Default: the smaller of 32 KiB and the probed L1 data cache. Must be at least 10 SIMD vectors and at most the probed L1 data cache.])],
			  [simd_budget_arg=$enableval], [simd_budget_arg=auto])
AC_ARG_ENABLE([simd-block], [AS_HELP_STRING([--enable-simd-block=N], [SIMD vectors per term pass: auto (default, 8 or the largest allowed if smaller), or a power of two up to the largest that fits the term-stack budget at the probed width.])],
			  [simd_block=$enableval], [simd_block=auto])
if test $simd_lanes_double -lt 1 || test $simd_lanes_float -lt 1; then
	AC_MSG_ERROR([could not probe the SIMD width for --enable-arch=$arch; the compiler's native_simd::size() failed under TARGET_ARCH])
fi
simd_vec_bytes=$(( simd_lanes_double*8 > simd_lanes_float*4 ? simd_lanes_double*8 : simd_lanes_float*4 ))
if test x$simd_budget_arg = xauto; then :; else
	simd_budget_ok=no
	if test -n "$simd_budget_arg" && test -z "$(echo "$simd_budget_arg" | tr -d 0-9)" && test $simd_budget_arg -ge $(( 10 * simd_vec_bytes )) && test $simd_budget_arg -le $simd_l1d; then
		simd_budget_ok=yes
	fi
	if test x$simd_budget_ok = xno; then
		AC_MSG_ERROR([invalid argument for '--enable-simd-budget': $simd_budget_arg. Use a byte count from $(( 10 * simd_vec_bytes )) (10 vectors of $simd_vec_bytes bytes) up to the probed L1 data cache of $simd_l1d bytes.])
	fi
	SIMD_BLOCK_BUDGET=$simd_budget_arg
fi
if test $(( 10 * simd_vec_bytes )) -gt $SIMD_BLOCK_BUDGET; then
	AC_MSG_ERROR([a $simd_vec_bytes-byte SIMD vector does not fit the $SIMD_BLOCK_BUDGET-byte term-stack budget even as a block of 1])
fi
# Largest power of two whose 10 term arrays fit the budget at this width.
simd_block_max=1
simd_block_list=1
while test $(( 10 * simd_block_max * 2 * simd_vec_bytes )) -le $SIMD_BLOCK_BUDGET; do
	simd_block_max=$(( simd_block_max * 2 ))
	simd_block_list="$simd_block_list, $simd_block_max"
done
if test x$simd_block = xauto; then
	if test $simd_block_max -lt 8; then simd_block=$simd_block_max; else simd_block=8; fi
fi
simd_block_ok=no
if test -z "$(echo "$simd_block" | tr -d 0-9)" && test -n "$simd_block"; then
	p=1
	while test $p -le $simd_block_max; do
		if test $p -eq $simd_block; then simd_block_ok=yes; fi
		p=$(( p * 2 ))
	done
fi
if test x$simd_block_ok = xno; then
	AC_MSG_ERROR([invalid argument for '--enable-simd-block': $simd_block. At this width (double $simd_lanes_double, float $simd_lanes_float lanes) the allowed values are auto or one of: $simd_block_list])
fi
simd_block_bytes=$(( 10 * simd_block * simd_vec_bytes ))
SIMD_BLOCK_FLAGS="-DCHANGA_SIMD_BLOCK_MULT=$simd_block -DCHANGA_SIMD_BLOCK_BUDGET=$SIMD_BLOCK_BUDGET"
AC_SUBST([SIMD_BLOCK_FLAGS])
AC_MSG_NOTICE([L1 data cache: $simd_l1d bytes (from $simd_l1d_src); term-stack budget: $SIMD_BLOCK_BUDGET bytes])
AC_MSG_NOTICE([SIMD block: $simd_block vector(s) per term pass, $simd_block_bytes bytes of term stack (budget $SIMD_BLOCK_BUDGET); allowed at this width: $simd_block_list])

# -----------------------------------------------------------------------------
# ---- Gravity Options --------------------------------------------------------
# -----------------------------------------------------------------------------

# Use single-precision for gravity calculations
ARG_ENABLE([float], [use single-precision gravity calculations], [FLAG_FLOAT], [-DCOSMO_FLOAT], [no])

# Hexadecapole expansion for gravity
ARG_ENABLE([hexadecapole], [hexadecapole expansions in gravity], [HEXADECAPOLE], [-DHEXADECAPOLE], [yes])

# physical softening in comoving coordinates
ARG_ENABLE([changesoft], [physical softening], [FLAG_CHANGESOFT], [-DCHANGESOFT], [yes])

# collision detection
ARG_ENABLE([collision], [collision detection], [FLAG_COLLISION], [-DCOLLISION], [no])

# 128 bit keys:
ARG_ENABLE([bigkeys], [128 bit hash keys], [FLAG_BIGKEYS], [-DBIGKEYS], [no])

# Tree-node cache: charm's process-shared CkTreeCacheManager (SMP node
# cache) or the per-PE CkCacheManager. Default: the SMP cache when this
# charm build provides CkTreeCache.h.
AC_ARG_ENABLE([smpcache], [AS_HELP_STRING([--enable-smpcache],
	[process-shared SMP tree-node cache (charm CkTreeCacheManager); default yes if the charm build has CkTreeCache.h])],
	[case "$enableval" in
		  yes | no ) smpcache=$enableval;;
		  *) AC_MSG_ERROR([invalid argument for '--enable-smpcache': $enableval]);;
	 esac],
	[if test -f "$CHARMINC/CkTreeCache.h"; then smpcache=yes; else
	   smpcache=no
	   AC_MSG_NOTICE([$CHARMINC/CkTreeCache.h not found: tree nodes use CkCacheManager (--enable-smpcache=no)])
	 fi])
if test x$smpcache = xyes; then
	if test ! -f "$CHARMINC/CkTreeCache.h"; then
		AC_MSG_ERROR([--enable-smpcache=yes needs $CHARMINC/CkTreeCache.h (charm branch with CkTreeCacheManager)])
	fi
	FLAG_SMPCACHE=-DCHANGA_SMPCACHE=1
else
	FLAG_SMPCACHE=""
fi
AC_SUBST([FLAG_SMPCACHE])

# DTADJUST
ARG_ENABLE([dtadjust], [emergency timestep adjust], [FLAG_DTADJUST], [-DDTADJUST], [yes])

# Interaction list version
AC_ARG_ENABLE([interlist],
	[AS_HELP_STRING([--enable-interlist], [interaction list version])],
	[interlist=$enableval], [interlist=2])
case $interlist in
	0|1|2) FLAG_INTERLIST="-DINTERLIST_VER=$interlist";;
	*  ) AC_MSG_ERROR([invalid argument for '--enable-interlist': $interlist]);;
esac
AC_SUBST([FLAG_INTERLIST])

# Tree building
AC_ARG_ENABLE([tree-build],
	[AS_HELP_STRING([--enable-tree-build], [tree building (merge-remote,split-phase)])],
	[tree_build=$enableval], [tree_build=merge-remote])
case $tree_build in
	# merges remote requests before sending; local trees built after requests sent
	merge-remote ) FLAG_TREE_BUILD="-DMERGE_REMOTE_REQUESTS";;
	# no merging of remote requests on PE; local trees built after requests sent
	split-phase  ) FLAG_TREE_BUILD="-DSPLIT_PHASE_TREE_BUILD";;
	*            ) AC_MSG_ERROR([invalid argument for '--enable-tree-build': $tree_build]);;
esac
AC_SUBST([FLAG_TREE_BUILD])

# -----------------------------------------------------------------------------
# ---- Gas Options ------------------------------------------------------------
# -----------------------------------------------------------------------------

# NSMOOTHINNER smoothing adjustment
ARG_ENABLE([nsmoothinner], [nsmoothinner feedback], [FLAG_NSMOOTHINNER], [-DNSMOOTHINNER], [no])

# Gas particle splitting
ARG_ENABLE([splitgas], [gas particle splitting], [FLAG_SPLITGAS], [-DSPLITGAS], [no])

# Select SPH interpolation kernel
# --- Deprecated flags ---
ARG_ENABLE([wendland], [DEPRECATED. Use --enable-sph-kernel=wendland], [flag_sph_wendland_deprecated], [wendland], [none])
ARG_ENABLE([m6kernel], [DEPRECATED. Use --enable-sph-kernel=m6], [flag_sph_m6kernel_deprecated], [m6kernel], [none])
#------------------------
AC_ARG_ENABLE([sph_kernel], [AS_HELP_STRING([--enable-sph-kernel], [SPH interpolation kernel (m4,m6,wendland)])],
				[sph_kernel=$enableval], [sph_kernel=sph_none])
if test x$sph_kernel = xsph_none -a x$flag_sph_m6kernel_deprecated != x; then sph_kernel=$flag_sph_m6kernel_deprecated; fi
if test x$sph_kernel = xsph_none -a x$flag_sph_wendland_deprecated != x; then sph_kernel=$flag_sph_wendland_deprecated; fi
case $sph_kernel in
	sph_none|"m4") FLAG_SPH_KERNEL="-DM4KERNEL=1 -DWENDLAND=0 -DM6KERNEL=0";;
	m6           ) FLAG_SPH_KERNEL="-DM4KERNEL=0 -DWENDLAND=0 -DM6KERNEL=1";;
	wendland     ) FLAG_SPH_KERNEL="-DM4KERNEL=0 -DWENDLAND=1 -DM6KERNEL=0";;
	*            ) AC_MSG_ERROR([invalid argument for '--enable-sph-kernel': $sph_kernel]);;
esac
AC_SUBST([FLAG_SPH_KERNEL])

# Cooling
AC_ARG_ENABLE([cooling],
	[AS_HELP_STRING([--enable-cooling], [gas cooling (none,planet,cosmo,boley,metal,H2,grackle)])],
	[cooling=$enableval], [cooling=none])
case $cooling in
	no|none	) FLAG_COOLING="-DCOOLING_NONE";;
	planet	) FLAG_COOLING="-DCOOLING_PLANET";;
	cosmo	) FLAG_COOLING="-DCOOLING_COSMO";;
	boley   ) FLAG_COOLING="-DCOOLING_BOLEY";;
	metal   ) FLAG_COOLING="-DCOOLING_METAL";;
	H2      ) FLAG_COOLING="-DCOOLING_MOLECULARH";;
	grackle	) FLAG_COOLING="-DCOOLING_GRACKLE";;
	*		) AC_MSG_ERROR([invalid argument for '--enable-cooling': $cooling]);;
esac
AC_SUBST([FLAG_COOLING])

if test "$cooling" = "grackle" ; then
   ac_cv_libhdf5="yes"
   AC_CHECK_LIB([hdf5], [H5Fcreate], [], [ac_cv_libhdf5=no]) 
   if test $ac_cv_libhdf5 = "no" ; then
       AC_MSG_WARN([HDF5 library needed for Grackle, but not found]);
       AC_MSG_WARN([Try setting LDFLAGS environment with -L<hd5libdir>]);
       exit
   fi
   ac_cv_libgrackle="yes"
   AC_CHECK_HEADER(grackle.h, [], [],
[[
#define CONFIG_BFLOAT_8
]])
   if test "$ac_cv_header_grackle_h" == no
   then
       AC_MSG_WARN([grackle header needed for Grackle, but not found])
       AC_MSG_WARN([Try setting CPPFLAGS environment with -I <grackledir>])
       exit
   fi
   AC_CHECK_LIB([grackle], [initialize_chemistry_data], [], [ac_cv_libgrackle=no], [-lhdf5]) 
   if test $ac_cv_libgrackle = "no" ; then
       AC_MSG_WARN([grackle library needed for Grackle, but not found]);
       AC_MSG_WARN([Try setting LDFLAGS environment with -L<gracklelibdir>]);
       AC_MSG_WARN([Also remember to set LD_LIBRARY_PATH when running, if grackle and hdf5 are dynamic libraries]);
       exit
   fi
fi

# Stochastic IMF
AC_ARG_ENABLE([stoch], 
    [AS_HELP_STRING([--enable-stoch], [Enable stochastic IMF (12,24)])],
    [stoch=$enableval], [stoch=no])
case $stoch in
    no|none ) FLAG_STOCH="";;
    12      ) FLAG_STOCH="-DSTOCH12";;
    24      ) FLAG_STOCH="-DSTOCH24";;
    *       ) AC_MSG_ERROR([invalid argument for '--enable-stoch': $stoch]);;
esac
AC_SUBST([FLAG_STOCH])
 
# Velocity damping
ARG_ENABLE([damping], [velocity damping in glasses], [FLAG_DAMPING], [-DDAMPING], [no])

# diffusion (thermal and metal)
ARG_ENABLE([diffusion], [thermal and metal diffusion], [FLAG_DIFFUSION], [-DDIFFUSION], [yes])

# Limit supernova feedback
# By default this also enables DIFFHARMONIC
ARG_ENABLE([feedbacklimit], [limit diffusion of feedback energy], [FLAG_FEEDBACKDIFFLIMIT], [-DFEEDBACKDIFFLIMIT], [no])
if test x$FLAG_FEEDBACKDIFFLIMIT = x"-DFEEDBACKDIFFLIMIT"; then
	FLAG_DIFFHARMONIC="-DDIFFUSIONHARMONIC";
fi
AC_SUBST([FLAG_DIFFHARMONIC])

# SUPERBUBBLE FEEDBACK
ARG_ENABLE([superbubble], [superbubble feedback], [FLAG_SUPERBUBBLE], [-DSUPERBUBBLE], [no])
if test "$FLAG_SUPERBUBBLE" = "-DSUPERBUBBLE" -a x"$FLAG_DIFFUSION" = x ; then
    AC_MSG_ERROR([SUPERBUBBLE requires diffusion.  Enable it with --enable-diffusion]);
fi
if test "$FLAG_SUPERBUBBLE" = "-DSUPERBUBBLE" -a "$FLAG_COOLING" = "-DCOOLING_NONE" ; then
    AC_MSG_ERROR([SUPERBUBBLE requires cooling.  Enable it with --enable-cooling]);
fi
 
# Dust self-shielding for column length calculation with molecular hydrogen
ARG_ENABLE([shieldsf], [Dust self-shielding star formation], [FLAG_SHIELDSF], [-DSHIELDSF], [no])
if test "$FLAG_SHIELDSF" = "-DSHIELDSF" -a "$FLAG_COOLING" != "-DCOOLING_MOLECULARH" ; then
    AC_MSG_WARN([SHIELDSF requires molecular hydrogen cooling.  Enable it with --enable-cooling=H2]);
fi

# Calculate artificial viscosity from Cullen & Dehnen 2010
ARG_ENABLE([cullenalpha], [Cullen Dehnen artificial viscosity], [FLAG_CULLENALPHA], [-DCULLENALPHA], [no])

# Use alternative calculation of viscosity term similar to Morris & Monahan (1997)
ARG_ENABLE([vsigvisc], [alternative Monahan artificial viscosity], [FLAG_VSIGVISC], [-DVSIGVISC], [yes])

# Geometryic Density forces (Gasoline2 Wadsley+ 2007)
ARG_ENABLE([gdforce], [Geometric Density forces], [FLAG_GDFORCE], [-DGDFORCE], [yes])

# Jeans pressure floor based on gravitational softening
ARG_ENABLE([jeanssoft], [gravitational softening jeans floor], [FLAG_JEANSSOFTONLY], [-DJEANSSOFTONLY], [yes])

# SIDM interactions
ARG_ENABLE([sidminter], [SIDM interactions], [FLAG_SIDMINTERACT], [-DSIDMINTERACT], [no])

# -----------------------------------------------------------------------------
# ---- Charm++ Options --------------------------------------------------------
# -----------------------------------------------------------------------------

# Default load balancer
ARG_ENABLE([default-lb], [default load balancer], [DEFAULT_LB], [MultistepLB_notopo], [yes])

# Enable projections
ARG_ENABLE([projections], [Charm++ projections], [PROJECTIONS], [yes], [no])
if test x$PROJECTIONS = xyes -a x$CMK_TRACE_ENABLED = x0; then
	AC_MSG_ERROR([You must enable tracing in Charm++ before using it in ChaNGa])
fi

# -----------------------------------------------------------------------------
# ---- Compiler Options -------------------------------------------------------
# -----------------------------------------------------------------------------

AC_ARG_ENABLE([opts], [AS_HELP_STRING([--enable-opts], [DEPRECATED - Do not use])], [], [])

# Sanitizers
AC_ARG_ENABLE([sanitizer],
	[AS_HELP_STRING([--enable-sanitizer], [LLVM sanitizers])],
	[sanitizer=$enableval], [sanitizer=no])
case $sanitizer in
	no|none) FLAG_SANITIZER=no;;
	yes    ) FLAG_SANITIZER=address;;  # default to the AddressSanitizer
	*      ) FLAG_SANITIZER=$sanitizer;;
esac
if test ! x$FLAG_SANITIZER = xno; then
	COMPILER_FLAG_REQUIRE([-fsanitize=$FLAG_SANITIZER],[$CXX does not support the $FLAG_SANITIZER sanitizer])
	COMPILER_FLAG_REQUIRE([-fno-omit-frame-pointer],[-fno-omit-frame-pointer is required when using the sanitizers])
fi
AC_SUBST([FLAG_SANITIZER])

# Checks for typedefs, structures, and compiler characteristics.
AC_HEADER_STDBOOL
AC_C_CONST
AC_C_INLINE
AC_TYPE_SIZE_T
AC_CHECK_TYPES([u_int64_t, u_quad_t, int64_t, quad_t, quad])

# Checks for library functions. AC_FUNC_MALLOC and AC_FUNC_REALLOC are not used:
# they would need the rpl_malloc replacement, which nothing reads.
AC_CHECK_FUNCS([malloc realloc floor memset pow sqrt strchr])
AC_CHECK_LIB([xdr], [xdr_hyper])
AC_CHECK_FUNCS([xdr_hyper])

####################### CUDA #######################
m4_include([cuda.ac])
##################### END CUDA #####################

AC_CONFIG_FILES([Makefile $STRUCT_DIR/Makefile])
AC_OUTPUT

echo "***************************************************************"
echo "Configuration Summary for AC_PACKAGE_NAME AC_PACKAGE_VERSION:"
echo
echo "    "Charm path "      " $CHARM_PATH
echo "    "Charm compiler"   " $CHARMC
echo "    "C++ compiler"     " $CXX
echo
echo "    "Gravity Flags "   " $HEXADECAPOLE $FLAG_FLOAT $FLAG_CHANGESOFT $FLAG_DTADJUST $FLAG_TREE_BUILD $FLAG_SIDMINTERACT
echo "    "SPH flags "       " $FLAG_SPH_KERNEL $FLAG_DAMPING $FLAG_COOLING $FLAG_DIFFUSION $FLAG_FEEDBACKDIFFLIMIT $FLAG_DIFFHARMONIC $FLAG_CULLENALPHA $FLAG_VSIGVISC $FLAG_GDFORCE $FLAG_JEANSSOFTONLY $FLAG_SUPERBUBBLE
echo "    "Misc Flags "      " projections=$PROJECTIONS $FLAG_BIGKEYS smpcache=$smpcache sanitizer=$FLAG_SANITIZER collision=$FLAG_COLLISION $FLAG_STOCH
echo "    "Load balancer "   " $DEFAULT_LB
echo "    "CPU architecture" " $TARGET_ARCH
if test -n "$FLAG_FLOAT"; then simd_prec=float; simd_lanes_cosmo=$simd_lanes_float; else simd_prec=double; simd_lanes_cosmo=$simd_lanes_double; fi
echo "    "SIMD mode "       " $arch "($CXX_STD)"
echo "    "SIMD width "      " $simd_lanes_cosmo lanes for $simd_prec gravity "(double $simd_lanes_double, float $simd_lanes_float)"
echo "    "SIMD block "      " "$simd_block vector(s) per term pass ($simd_block_bytes bytes of term stack, budget $SIMD_BLOCK_BUDGET of L1d $simd_l1d bytes from $simd_l1d_src)"
echo "    "Settings "        " hexadecapole=$(test -n "$HEXADECAPOLE" && echo yes || echo no) bigkeys=$(test -n "$FLAG_BIGKEYS" && echo yes || echo no) changesoft=$(test -n "$FLAG_CHANGESOFT" && echo yes || echo no) collision=$(test -n "$FLAG_COLLISION" && echo yes || echo no) smpcache=$smpcache
if test x$ENABLE_CUDA = xyes; then
	echo
	echo " CUDA Options"
	echo " ------------------------------"
	echo "    "Toolkit directory" " $CUDA_DIR
	echo "    "nvcc path "        " $NVCC_PATH
	echo "    "Link libraries "   " $CUDA_LIBS
	echo "    "Compute level "    " $CUDA_LEVEL
	echo "    "Tree walk on GPU " " $FLAG_GPU_LOCAL_TREE_WALK
	
	
	if test ! x$FLAG_SANITIZER = xno; then
		echo
		echo !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
		echo !
		echo ! You are using a sanitizer with CUDA. In order to avoid spurious errors,
		echo ! you will need to export the following before running ChaNGa
		echo !
		echo !"     " ASAN_OPTIONS=protect_shadow_gap=0:replace_intrin=0:detect_leaks=0
		echo !
		echo !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
	fi
fi

echo
