project(
  'cpmdc',
  ['c', 'fortran'],
  version: files('version.txt'),
  meson_version: '>=1.5.2',
  default_options: ['warning_level=2', 'c_std=c11'],
)

cc = meson.get_compiler('c')
add_project_arguments(
  '-DCPMDC_VERSION_STRING="' + meson.project_version() + '"',
  language: 'c',
)
fc = meson.get_compiler('fortran')
has_sanitize = get_option('b_sanitize') not in ['', 'none']
# An ASan libcpmdc loaded by ctypes aborts unless the ASan runtime is the
# first library of the interpreter process. Those tests also start a compiler,
# which inherits the preload. CPython, its extension modules, and the compiler
# do not free their pools, so LeakSanitizer aborts them. Leak detection stays
# on for serial C and Fortran tests that do not preload; MPI and pwscale tests
# disable it in tests/run_mpi_test.py.
fs = import('fs')
asan_preload_env = {}
if 'address' in get_option('b_sanitize').split(',')
  asan_runtime = ''
  if cc.get_id() == 'gcc'
    asan_probe = run_command(
      cc.cmd_array(),
      '-print-file-name=libasan.so',
      check: true,
    ).stdout().strip()
    if asan_probe != '' and fs.is_file(asan_probe)
      asan_runtime = asan_probe
    endif
  elif cc.get_id() == 'clang' and host_machine.system() == 'linux'
    foreach asan_rt_name : [
      'libclang_rt.asan-' + host_machine.cpu_family() + '.so',
      'libclang_rt.asan.so',
    ]
      asan_probe = run_command(
        cc.cmd_array(),
        '-print-file-name=' + asan_rt_name,
        check: false,
      )
      if asan_probe.returncode() == 0
        asan_candidate = asan_probe.stdout().strip()
        if asan_candidate != '' and asan_candidate != asan_rt_name and fs.is_file(
          asan_candidate,
        )
          asan_runtime = asan_candidate
          break
        endif
      endif
    endforeach
    if asan_runtime != '' and cc.has_link_argument('-shared-libasan')
      add_project_link_arguments(
        '-shared-libasan',
        '-Wl,-rpath,' + fs.parent(asan_runtime),
        language: 'c',
      )
    else
      asan_runtime = ''
    endif
  endif
  if asan_runtime != ''
    asan_preload_env = {
      'LD_PRELOAD': asan_runtime,
      'ASAN_OPTIONS': 'halt_on_error=1:abort_on_error=1:print_summary=1:detect_leaks=0',
    }
  endif
endif
asan_preload_missing = 'address' in get_option('b_sanitize').split(',') and asan_preload_env.keys().length() == 0
# One BLAS/OpenMP thread per Meson worker so parallel tests do not oversubscribe
# OpenBLAS. Meson replaces OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, and
# MKL_NUM_THREADS on child processes (see build-options.org). A per-test env
# keyword still wins on conflicts.
add_test_setup(
  'blasthreads',
  env: environment(
    {
      'OPENBLAS_NUM_THREADS': '1',
      'OMP_NUM_THREADS': '1',
      'MKL_NUM_THREADS': '1',
    },
  ),
  is_default: true,
)
quadmath_dep = fc.find_library('quadmath', required: false)
python = find_program('python3')
run_mpi_test = meson.current_source_dir() / 'tests' / 'run_mpi_test.py'
schema_wrap_version = run_command(
  python,
  [
    '-c',
    'import re, sys; print("rgconf@" + re.search(r"directory = rgconf-([0-9a-f]+)", open(sys.argv[1]).read()).group(1))',
    meson.current_source_dir() / 'subprojects/rgconf-schema.wrap',
  ],
  check: true,
).stdout().strip()
add_project_arguments(
  '-DCPMDC_SCHEMA_VERSION="' + schema_wrap_version + '"',
  language: 'c',
)
# Every in-tree target but libcpmdc compiles the cpmdc sources or links a
# static archive. libcpmdc adds CPMDC_BUILDING_LIBRARY, which takes precedence.
add_project_arguments('-DCPMDC_STATIC', language: 'c')
math_dep = cc.find_library('m', required: false)
dl_dep = dependency('dl', required: false)
if not dl_dep.found()
  dl_dep = cc.find_library('dl', required: false)
endif
cmocka_dep = dependency('cmocka', required: get_option('with_tests'))
if get_option('with_tests')
  cmocka_header_library_probe = '''
    #include <stdarg.h>
    #include <stddef.h>
    #include <setjmp.h>
    #include <cmocka.h>

    int main(void) {
      int lhs = 0;
      int rhs = 1;
      assert_ptr_not_equal(&lhs, &rhs);
      return 0;
    }
  '''
  if not cc.links(
    cmocka_header_library_probe,
    name: 'cmocka-header-library-match',
    dependencies: [cmocka_dep],
  )
    error(
      'cmocka header/library mismatch: Meson resolved libcmocka via dependency("cmocka"), but the active include path resolves a different cmocka.h. Point pkg-config/CMake and CFLAGS includes at one cmocka install (for pixi, set PKG_CONFIG to ${CONDA_PREFIX}/bin/pkgconf, which the pixi activation does, so the host pkg-config is not used), or use a pure system cmocka toolchain.',
    )
  endif
endif

inc = include_directories('include', 'src')
cpmd_root = get_option('cpmd_root')
has_cpmd = get_option('with_cpmd') and cpmd_root != ''
need_capnp_c = true

common_c_args = []
capnp_generated_c_args = []
if cc.get_id() != 'msvc'
  common_c_args += ['-Wall', '-Wextra', '-Wpedantic']
endif
# No contraction: a multiply and an add stay separate on every build target.
# MSVC /fp:precise does not contract. Register these before any subproject call.
if cc.get_id() == 'msvc'
  add_global_arguments('/fp:precise', language: 'c')
elif cc.has_argument('-ffp-contract=off')
  add_global_arguments('-ffp-contract=off', language: 'c')
endif
if fc.get_id() == 'msvc'
  add_global_arguments('/fp:precise', language: 'fortran')
elif fc.has_argument('-ffp-contract=off')
  add_global_arguments('-ffp-contract=off', language: 'fortran')
endif
# conda-forge compilers export CFLAGS=-march=nocona, which is above x86-64.
# A later -march on the compiler command replaces it. armv8-a is the aarch64 baseline.
if host_machine.cpu_family() == 'x86_64'
  if cc.has_argument('-march=x86-64')
    add_global_arguments('-march=x86-64', language: 'c')
  endif
  if fc.has_argument('-march=x86-64')
    add_global_arguments('-march=x86-64', language: 'fortran')
  endif
elif host_machine.cpu_family() == 'aarch64'
  if cc.has_argument('-march=armv8-a')
    add_global_arguments('-march=armv8-a', language: 'c')
  endif
  if fc.has_argument('-march=armv8-a')
    add_global_arguments('-march=armv8-a', language: 'fortran')
  endif
endif
if cc.get_id() in ['gcc', 'clang']
  capnp_generated_c_args += ['-Wno-missing-field-initializers']
endif

minimage_dep = dependency(
  'minimage',
  version: '>=0.1.4',
  fallback: ['minimage', 'minimage_dep'],
  default_options: ['with_tests=false', 'with_examples=false'],
)
# Cutoff pairs. The subproject is linkcell. A session does not call it.
linkcell_dep = dependency(
  'linkcell',
  version: '>=0.7.0',
  fallback: ['linkcell', 'linkcell_dep'],
  default_options: [
    'with_tests=false',
    'with_examples=false',
    'with_gpulite=disabled',
    'eh_shared=false',
    'use_openmp=false',
  ],
)
rgsafemath_dep = dependency(
  'rgsafemath',
  version: '>=0.25.0',
  fallback: ['rgsafemath', 'rgsafemath_dep'],
  default_options: [
    'build_tests=false',
    'build_fortran=false',
    'with_highway=disabled',
    'with_par=false',
    'localize_static=true',
  ],
)
if rgsafemath_dep.type_name() == 'internal'
  rgsafemath_static_name = host_machine.system() == 'windows' ? 'rgsafemath.lib' : 'librgsafemath.a'
  custom_target(
    'install-rgsafemath-static',
    input: subproject('rgsafemath').get_variable('rgsafemath_lib'),
    output: rgsafemath_static_name,
    command: [
      python,
      '-c',
      'import shutil, sys; shutil.copyfile(sys.argv[1], sys.argv[2])',
      '@INPUT@',
      '@OUTPUT@',
    ],
    install: true,
    install_dir: get_option('libdir'),
    install_tag: 'devel',
  )
endif

cpmdc_params_sources = []
cpmdc_params_deps = []
cpmdc_params_includes = []
cpmdc_apply_f_dep = []
cpmd_embed_f_args = []
if fc.has_argument('-ffree-line-length-none')
  cpmd_embed_f_args += ['-ffree-line-length-none']
endif
if need_capnp_c
  capnp = find_program('capnp')
  # b_sanitize=none: sanitizer lanes cover first-party code; the vendored
  # c-capnproto runtime has known UB (left-shift negative, null memcpy).
  capnp_c_project = subproject(
    'c-capnproto',
    default_options: ['b_sanitize=none'],
  )
  capnp_c_dep = capnp_c_project.get_variable('capnp_c_dep')
  capnpc_c = capnp_c_project.get_variable('capnpc_c')
  # Canonical contract pinned via subprojects/rgconf-schema.wrap. The
  # vendored schema/Potentials.capnp and schema/common.capnp must stay
  # byte-identical (schema-sync-potential and schema-sync-common).
  rgconf_schema = subproject(
    'rgconf-schema',
    required: get_option('schema_sync'),
  )
  rgconf_schema_found = rgconf_schema.found()
  if rgconf_schema_found
    rgconf_potential_capnp = rgconf_schema.get_variable('potential_capnp_file')
    rgconf_common_capnp = rgconf_schema.get_variable('common_capnp_file')
  endif
  subdir('schema')
  cpmdc_params_sources = [
    'src/cpmdc_params.c',
    'src/cpmdc_cell_rank.c',
    potentials_capnp_c_src,
  ]
  cpmdc_params_deps = [capnp_c_dep, potentials_capnp_c_dep, rgsafemath_dep]
  cpmdc_params_includes = [include_directories('schema')]

  # Public capnp-fortran: decode CPMDParams in Fortran (retire exploded setters).
  capnp_fortran_proj = subproject('capnp-fortran')
  capnp_fortran_dep = capnp_fortran_proj.get_variable('capnp_fortran_dep')
  capnpc_fortran = capnp_fortran_proj.get_variable('capnpc_fortran')
  potentials_capnp_f = custom_target(
    'potentials-capnp-f',
    input: [
      meson.current_source_dir() / 'schema' / 'Potentials.capnp',
      meson.current_source_dir() / 'schema' / 'common.capnp',
    ],
    output: ['potentials_capnp.f90', 'common_capnp.f90'],
    command: [
      python,
      meson.current_source_dir() / 'tools' / 'capnpc_fortran_compile.py',
      capnp,
      capnpc_fortran,
      meson.current_source_dir() / 'schema',
      '@OUTDIR@',
      '@INPUT@',
      '@OUTPUT0@',
      '@OUTPUT1@',
    ],
  )
  cpmdc_apply_f = static_library(
    'cpmdc_apply_f',
    [potentials_capnp_f, 'src/cpmdc_embed_apply_params.f90'],
    dependencies: capnp_fortran_dep,
    # Generated Cap'n Proto Fortran exceeds the 132-column free-form default.
    fortran_args: cpmd_embed_f_args,
    install: false,
  )
  cpmdc_apply_f_dep = declare_dependency(
    link_with: cpmdc_apply_f,
    dependencies: capnp_fortran_dep,
  )
endif

mpi_c_dep = dependency('mpi', language: 'c', required: get_option('with_mpi'))
stub_c_args = common_c_args + capnp_generated_c_args
stub_deps = []
if mpi_c_dep.found()
  stub_c_args += ['-DCPMDC_HAVE_MPI=1']
  stub_deps += [mpi_c_dep]
endif

cpmdc_stub = static_library(
  'cpmdc_stub',
  [
    'src/cpmdc_stub.c',
    'src/cpmdc_xlbomd.c',
    'src/cpmdc_features.c',
    'src/cpmdc_adopt.c',
  ],
  include_directories: inc,
  c_args: stub_c_args,
  dependencies: stub_deps,
  install: false,
)

cpmdc_stub_dep = declare_dependency(
  link_with: cpmdc_stub,
  include_directories: inc,
  dependencies: stub_deps,
)

# ISO_C embed without libcpmd: deterministic reference PEF for tests and dlopen users.
cpmd_embed_link = []
cpmd_embed_inc = [inc]
cpmd_extra_objects = []
cpmd_mpi_dep = []
if has_cpmd
  cpmd_lib = cpmd_root / 'lib' / 'libcpmd.a'
  cpmd_obj = cpmd_root / 'obj'
  cpmd_src = cpmd_root / 'src'
  lib_check = run_command(
    python,
    [
      '-c',
      'import pathlib, sys; p = pathlib.Path(sys.argv[1]); sys.exit(0 if p.is_file() else 1)',
      cpmd_lib,
    ],
    check: false,
  )
  if lib_check.returncode() != 0
    error(
      'with_cpmd requires ' + cpmd_lib + ' (build OpenCPMD in cpmd_root first)',
    )
  endif
  cpmd_timetag_obj = cpmd_obj / 'timetag.o'
  timetag_check = run_command(
    python,
    [
      '-c',
      'import pathlib, sys; p = pathlib.Path(sys.argv[1]); sys.exit(0 if p.is_file() else 1)',
      cpmd_timetag_obj,
    ],
    check: false,
  )
  if timetag_check.returncode() != 0
    error(
      'with_cpmd requires ' + cpmd_timetag_obj + '. OpenCPMD leaves timetag out of libcpmd.a; build it with make -C ' + cpmd_obj + ' -f ' + cpmd_root + '/Makefile timetag.o',
    )
  endif
  # header calls timetag. OpenCPMD compiles that file outside libcpmd.a.
  cpmd_extra_objects += [cpmd_timetag_obj]
  cpmd_embed_f_args += [
    '-DCPMDC_HAS_CPMD=1',
    '-I' + cpmd_src,
    '-I' + cpmd_obj,
  ]
  cpmd_embed_link += [cpmd_lib]
  cpmd_mpi_dep = [
    dependency('mpi', language: 'fortran', required: true),
    mpi_c_dep.found() ? mpi_c_dep : dependency(
      'mpi',
      language: 'c',
      required: true,
    ),
  ]
  # foss puts BLAS behind FlexiBLAS. OpenBLAS is the backend that module loads.
  flexiblas = cc.find_library('flexiblas', required: false)
  openblas = cc.find_library('openblas', required: false)
  if flexiblas.found()
    cpmd_embed_link += [flexiblas]
  elif openblas.found()
    cpmd_embed_link += [openblas]
  else
    lapack = cc.find_library('lapack', required: false)
    blas = cc.find_library('blas', required: false)
    if lapack.found()
      cpmd_embed_link += [lapack]
    endif
    if blas.found()
      cpmd_embed_link += [blas]
    endif
  endif
  # FFTW3 when OpenCPMD was configured with -D__FFTW3 / -D__HAS_FFT_FFTW3.
  # An OpenMP build also needs the threaded planner (fftw3_omp) and libgomp.
  fftw3 = cc.find_library('fftw3', required: false)
  fftw3_omp = cc.find_library('fftw3_omp', required: false)
  gomp = cc.find_library('gomp', required: false)
  if fftw3_omp.found()
    cpmd_embed_link += [fftw3_omp]
  endif
  if fftw3.found()
    cpmd_embed_link += [fftw3]
  endif
  if gomp.found()
    cpmd_embed_link += [gomp]
  endif
  cpmd_embed_link += [math_dep, fc.find_library('gfortran', required: false)]
endif

cpmd_embed_sources = [
  'src/cpmdc.c',
  'src/cpmdc_periodic_embed.c',
  'src/cpmdc_xlbomd.c',
  'src/cpmdc_adopt.c',
  'src/cpmdc_orbital_limit.c',
  'src/cpmd_embed_c_api.F90',
  'src/cpmd_stop_intercept.c',
  'src/cpmdc_memfd.c',
  'src/cpmdc_embed_host.c',
  'src/cpmdc_geometry.c',
  'src/cpmdc_cp.c',
  'src/cpmdc_atoms_extras.c',
  'src/cpmdc_scf_report.c',
  'src/cpmdc_spin_state.c',
  'src/cpmdc_features.c',
  'src/cpmdc_capabilities.c',
] + cpmdc_params_sources
cpmd_embed_c_args = common_c_args + capnp_generated_c_args
if has_cpmd
  cpmd_embed_c_args += ['-DCPMDC_HAS_CPMD=1', '-DCPMDC_HAVE_MPI=1']
elif mpi_c_dep.found()
  cpmd_embed_c_args += ['-DCPMDC_HAVE_MPI=1']
  cpmd_mpi_dep += [mpi_c_dep]
endif
cpmd_embed_shell_c_args = cpmd_embed_c_args
if get_option('with_tests')
  cpmd_embed_shell_c_args += ['-DCPMDC_ENABLE_TEST_FAULTS=1']
endif
cpmd_link_multi = has_cpmd ? ['-Wl,--allow-multiple-definition'] : []
cpmdc_shared_link_args = []
cpmd_archive_math_libs = []
if has_cpmd
  if flexiblas.found()
    blas_link = ['-lflexiblas']
  elif openblas.found()
    blas_link = ['-lopenblas']
  else
    blas_link = ['-llapack', '-lblas']
  endif
  cpmd_archive_math_libs = blas_link + (
    fftw3_omp.found() ? ['-lfftw3_omp'] : []
  ) + (
    fftw3.found() ? [
        '-lfftw3',
      ] : []
  ) + (
    gomp.found() ? [
        '-lgomp',
      ] : []
  ) + [
    '-lgfortran',
    '-lquadmath',
    '-lm',
  ]
  cpmdc_shared_link_args = cpmd_link_multi + [
    '-Wl,--start-group',
    cpmd_root / 'lib' / 'libcpmd.a',
    '-Wl,--end-group',
  ] + cpmd_archive_math_libs
endif

cpmdc_embed_shell = static_library(
  'cpmdc_embed_shell',
  cpmd_embed_sources,
  include_directories: cpmd_embed_inc + cpmdc_params_includes,
  dependencies: cpmdc_params_deps + [
    math_dep,
    minimage_dep,
    rgsafemath_dep,
    cpmdc_apply_f_dep,
  ] + cpmd_mpi_dep,
  c_args: cpmd_embed_shell_c_args,
  fortran_args: cpmd_embed_f_args,
  link_args: has_cpmd ? [] : [],
  install: false,
)

if get_option('with_python')
  py = import('python').find_installation(pure: true)
  py_pkg_dir = py.get_install_dir() / 'cpmdc'
  # meson-python moves a library in libdir to .cpmdc.mesonpy.libs beside the
  # package, where cpmdc.find_library looks. A wheel stores no symlinks, so
  # the library has no soversion. Nothing goes to platlib: the wheel has no
  # extension module and is tagged py3-none-<platform>.
  cpmdc_shared_install = {'install_tag': 'python-runtime'}
else
  cpmdc_shared_install = {'soversion': meson.project_version().split('.')[0]}
endif

# Hidden visibility and CPMDC_API decide what the C sources export. gfortran
# ignores -fvisibility, so the BIND(C) glue and the static archives linked in
# (capnp, capnp-fortran, minimage, OpenCPMD) are held back by an export list
# generated from the same CPMDC_API declarations.
cpmdc_public_headers = files('include/cpmdc.h', 'include/cpmdc_features.h')
cpmdc_shared_link_depends = []
if fc.get_linker_id() in ['ld.bfd', 'ld.gold', 'ld.lld', 'ld.mold']
  cpmdc_export_list = custom_target(
    'libcpmdc-version-script',
    input: cpmdc_public_headers,
    output: 'libcpmdc.map',
    command: [
      python,
      files('scripts/abi_inventory.py'),
      '--version-script',
      '@OUTPUT@',
    ],
  )
  cpmdc_shared_link_args += [
    '-Wl,--version-script=' + cpmdc_export_list.full_path(),
  ]
  cpmdc_shared_link_depends += [cpmdc_export_list]
elif fc.get_linker_id().startswith('ld64')
  # ld64 requires every literal -exported_symbols_list name to be defined,
  # while wildcard entries match only defined symbols. The serial macOS
  # library lists the literal public C functions alone; an OpenCPMD build
  # adds wildcard patterns for the MPI Fortran COMMON blocks.
  cpmdc_export_command = [
    python,
    files('scripts/abi_inventory.py'),
    '--exported-symbols-list',
    '@OUTPUT@',
  ]
  if has_cpmd
    cpmdc_export_command += ['--mpi-fortran-sentinels']
  endif
  cpmdc_export_list = custom_target(
    'libcpmdc-exported-symbols',
    input: cpmdc_public_headers,
    output: 'libcpmdc.exp',
    command: cpmdc_export_command,
  )
  cpmdc_shared_link_args += [
    '-Wl,-exported_symbols_list,' + cpmdc_export_list.full_path(),
  ]
  cpmdc_shared_link_depends += [cpmdc_export_list]
endif

# install_rpath is what `meson install` writes. build_rpath stays unset so
# uninstalled binaries keep Meson's build-tree run path. $ORIGIN
# (@loader_path on macOS) is relative to the installed file. An empty
# install_rpath means that file does not need another library from the prefix.
if host_machine.system() == 'darwin'
  install_origin = '@loader_path'
else
  install_origin = '$ORIGIN'
endif
install_sibling_rpath = install_origin
install_plugin_rpath = install_origin + '/..'
# Executables are installed in bindir and load libraries from libdir.
# Counting bindir components is wrong for '.', absolute directories,
# '..', and trailing slashes. Meson keeps an absolute directory option
# when it lies outside prefix, and older Meson also keeps one that lies
# inside prefix. Resolve both against prefix, then take the normalised
# relative path. fs.relative_to returns the absolute path unchanged when
# the two locations cannot be related, which is not a usable run path.
fs = import('fs')
install_prefix = get_option('prefix')
bindir_opt = get_option('bindir')
libdir_opt = get_option('libdir')
resolved_bindir = fs.is_absolute(bindir_opt) ? bindir_opt : install_prefix / bindir_opt
resolved_libdir = fs.is_absolute(libdir_opt) ? libdir_opt : install_prefix / libdir_opt
includedir_opt = get_option('includedir')
resolved_includedir = fs.is_absolute(includedir_opt) ? includedir_opt : install_prefix / includedir_opt
install_lib_from_bin = fs.relative_to(resolved_libdir, resolved_bindir).replace(
  '\\',
  '/',
)
if install_lib_from_bin == '' or fs.is_absolute(install_lib_from_bin) or install_lib_from_bin.contains(
  ':',
) or install_lib_from_bin.contains(
  '$',
)
  error(
    'cannot express an install run path from ' + resolved_bindir + ' to ' + resolved_libdir + ' (' + install_lib_from_bin + ')',
  )
endif
if install_lib_from_bin == '.'
  install_exe_rpath = install_origin
else
  install_exe_rpath = install_origin + '/' + install_lib_from_bin
endif

cpmdc_shared = shared_library(
  'cpmdc',
  cpmd_embed_sources,
  include_directories: cpmd_embed_inc + cpmdc_params_includes,
  dependencies: cpmdc_params_deps + [
    math_dep,
    minimage_dep,
    rgsafemath_dep,
    cpmdc_apply_f_dep,
  ] + cpmd_mpi_dep,
  c_args: cpmd_embed_c_args + ['-DCPMDC_BUILDING_LIBRARY'],
  fortran_args: cpmd_embed_f_args,
  gnu_symbol_visibility: 'hidden',
  objects: cpmd_extra_objects,
  link_args: cpmdc_shared_link_args,
  link_depends: cpmdc_shared_link_depends,
  install: true,
  install_rpath: '',
  kwargs: cpmdc_shared_install,
)

if get_option('with_python')
  py.install_sources(
    'python/cpmdc/__init__.py',
    'python/cpmdc/_rank.py',
    'python/cpmdc/_elements.py',
    'python/cpmdc/ase.py',
    'python/cpmdc/gromacs.py',
    'python/cpmdc/ipi.py',
    'python/cpmdc/lammps.py',
    'python/cpmdc/csvr.py',
    'python/cpmdc/langevin.py',
    'python/cpmdc/py.typed',
    subdir: 'cpmdc',
  )
  install_data(
    'schema/Potentials.capnp',
    'schema/common.capnp',
    install_dir: py_pkg_dir / 'schema',
    install_tag: 'python-runtime',
  )
endif

cpmdc_shared_dep = declare_dependency(
  link_with: cpmdc_shared,
  include_directories: inc,
  dependencies: cpmdc_params_deps + [cpmdc_apply_f_dep],
)

run_target(
  'abi-inventory',
  command: [python, files('scripts/abi_inventory.py'), '--write', cpmdc_shared],
)

install_headers(
  'include/cpmdc.h',
  'include/cpmdc_export.h',
  'include/cpmdc_features.h',
  'include/cpmdc_restart.h',
  'include/cpmdc_cp.h',
  'include/cpmdc_csvr.h',
  'include/cpmdc_damp.h',
  'include/cpmdc_rattle.h',
  'include/cpmdc_gle.h',
  'include/cpmdc_langevin.h',
  'include/cpmdc_fire.h',
  'include/cpmdc_lbfgs.h',
  'include/cpmdc_bfgs.h',
  'include/cpmdc_cg.h',
  'include/cpmdc_steep.h',
  'include/cpmdc_baoab.h',
  'include/cpmdc_d3.h',
  'include/cpmdc_rdf.h',
  'include/cpmdc_neb.h',
  'include/cpmdc_nlist.h',
  subdir: 'cpmdc',
)

cpmdc_restart_lib = static_library(
  'cpmdc_restart',
  'src/cpmdc_restart.c',
  include_directories: inc,
  c_args: common_c_args,
  install: true,
)
cpmdc_restart_dep = declare_dependency(
  link_with: cpmdc_restart_lib,
  include_directories: inc,
)
# Opt-in ionic CSVR thermostat. The session does not call it.
# The shared library keeps its own soversion so a later change of the
# generator layout can bump it without following version.txt. A wheel
# stores no symlinks, so the with_python build leaves it unversioned
# and tags it python-runtime, which is where the loader looks beside
# the package.
cpmdc_csvr_static = static_library(
  'cpmdc_csvr',
  'src/cpmdc_csvr.c',
  include_directories: inc,
  c_args: common_c_args,
  dependencies: [math_dep, rgsafemath_dep],
  install: true,
)
if get_option('with_python')
  cpmdc_csvr_shared_install = {'install_tag': 'python-runtime'}
else
  cpmdc_csvr_shared_install = {'soversion': '0'}
endif
cpmdc_csvr_shared = shared_library(
  'cpmdc_csvr',
  'src/cpmdc_csvr.c',
  include_directories: inc,
  c_args: common_c_args,
  dependencies: [math_dep, rgsafemath_dep],
  install: true,
  install_rpath: '',
  kwargs: cpmdc_csvr_shared_install,
)
cpmdc_damp_lib = static_library(
  'cpmdc_damp',
  'src/cpmdc_damp.c',
  include_directories: inc,
  c_args: common_c_args,
  dependencies: [math_dep],
  install: true,
)
cpmdc_damp_dep = declare_dependency(
  link_with: cpmdc_damp_lib,
  include_directories: inc,
  dependencies: [math_dep],
)
# Opt-in RATTLE distance constraints. A session does not call them.
cpmdc_rattle_lib = static_library(
  'cpmdc_rattle',
  'src/cpmdc_rattle.c',
  include_directories: inc,
  c_args: common_c_args,
  dependencies: [math_dep, rgsafemath_dep],
  install: true,
)
cpmdc_rattle_dep = declare_dependency(
  link_with: cpmdc_rattle_lib,
  include_directories: inc,
  dependencies: [math_dep, rgsafemath_dep],
)
damp_bench = executable(
  'cpmdc-damp-bench',
  'bench/damp_electrons.c',
  include_directories: inc,
  c_args: common_c_args,
  dependencies: [cpmdc_damp_dep],
  install: false,
)
rattle_bench = executable(
  'cpmdc-rattle-bench',
  'bench/rattle_step.c',
  include_directories: inc,
  c_args: common_c_args,
  dependencies: [cpmdc_rattle_dep],
  install: false,
)
# Opt-in generalized Langevin propagator. A session does not call it.
cpmdc_gle_lib = static_library(
  'cpmdc_gle',
  'src/cpmdc_gle.c',
  include_directories: inc,
  c_args: common_c_args,
  dependencies: [math_dep, rgsafemath_dep],
  install: true,
)
cpmdc_gle_dep = declare_dependency(
  link_with: cpmdc_gle_lib,
  include_directories: inc,
  dependencies: [math_dep, rgsafemath_dep],
)
# The default prefix product stays the static archive. This copy exists
# so Python tests can load the same propagator. A wheel stores no
# symlinks, so a with_python build leaves the copy unversioned and tags
# it python-runtime. meson-python then places it in .cpmdc.mesonpy.libs
# beside the package, which is where the installed tests look.
if get_option('with_python')
  cpmdc_gle_shared_install = {'install_tag': 'python-runtime'}
else
  cpmdc_gle_shared_install = {}
endif
cpmdc_gle_shared = shared_library(
  'cpmdc_gle_load',
  'src/cpmdc_gle.c',
  include_directories: inc,
  c_args: common_c_args,
  dependencies: [math_dep, rgsafemath_dep],
  install: get_option('with_python'),
  install_rpath: '',
  kwargs: cpmdc_gle_shared_install,
)
# Opt-in ionic Langevin step. The session does not call it.
# The shared library keeps its own soversion so a later change of the
# step can bump it without following version.txt. A wheel stores no
# symlinks, so the with_python build leaves it unversioned and tags it
# python-runtime, which is where the loader looks beside the package.
cpmdc_langevin_static = static_library(
  'cpmdc_langevin',
  'src/cpmdc_langevin.c',
  include_directories: inc,
  c_args: common_c_args,
  dependencies: math_dep,
  install: true,
)
if get_option('with_python')
  cpmdc_langevin_shared_install = {'install_tag': 'python-runtime'}
else
  cpmdc_langevin_shared_install = {'soversion': '0'}
endif
cpmdc_langevin_shared = shared_library(
  'cpmdc_langevin',
  'src/cpmdc_langevin.c',
  include_directories: inc,
  c_args: common_c_args,
  dependencies: math_dep,
  install: true,
  install_rpath: '',
  kwargs: cpmdc_langevin_shared_install,
)
# Opt-in FIRE ionic relaxation. A session does not call it.
cpmdc_fire_lib = static_library(
  'cpmdc_fire',
  'src/cpmdc_fire.c',
  include_directories: inc,
  c_args: common_c_args,
  dependencies: [math_dep, rgsafemath_dep],
  install: true,
)
cpmdc_fire_dep = declare_dependency(
  link_with: cpmdc_fire_lib,
  include_directories: inc,
  dependencies: [math_dep, rgsafemath_dep],
)
# Opt-in L-BFGS ionic step. A session does not call it.
cpmdc_lbfgs_lib = static_library(
  'cpmdc_lbfgs',
  'src/cpmdc_lbfgs.c',
  include_directories: inc,
  c_args: common_c_args,
  dependencies: [math_dep, rgsafemath_dep],
  install: true,
)
cpmdc_lbfgs_dep = declare_dependency(
  link_with: cpmdc_lbfgs_lib,
  include_directories: inc,
  dependencies: [math_dep, rgsafemath_dep],
)
# Opt-in full-matrix BFGS ionic step. A session does not call it.
cpmdc_bfgs_lib = static_library(
  'cpmdc_bfgs',
  'src/cpmdc_bfgs.c',
  include_directories: inc,
  c_args: common_c_args,
  dependencies: [math_dep, rgsafemath_dep],
  install: true,
)
cpmdc_bfgs_dep = declare_dependency(
  link_with: cpmdc_bfgs_lib,
  include_directories: inc,
  dependencies: [math_dep, rgsafemath_dep],
)
# Opt-in Polak-Ribiere+ ionic step. A session does not call it.
cpmdc_cg_lib = static_library(
  'cpmdc_cg',
  'src/cpmdc_cg.c',
  include_directories: inc,
  c_args: common_c_args,
  dependencies: [math_dep, rgsafemath_dep],
  install: true,
)
cpmdc_cg_dep = declare_dependency(
  link_with: cpmdc_cg_lib,
  include_directories: inc,
  dependencies: [math_dep, rgsafemath_dep],
)
# Opt-in steepest-descent ionic step. A session does not call it.
cpmdc_steep_lib = static_library(
  'cpmdc_steep',
  'src/cpmdc_steep.c',
  include_directories: inc,
  c_args: common_c_args,
  dependencies: [math_dep, rgsafemath_dep],
  install: true,
)
cpmdc_steep_dep = declare_dependency(
  link_with: cpmdc_steep_lib,
  include_directories: inc,
  dependencies: [math_dep, rgsafemath_dep],
)
# Opt-in fixed-cell BAOAB ionic step. A session does not call it.
cpmdc_baoab_lib = static_library(
  'cpmdc_baoab',
  'src/cpmdc_baoab.c',
  include_directories: inc,
  c_args: common_c_args,
  dependencies: [math_dep, rgsafemath_dep],
  install: true,
)
cpmdc_baoab_dep = declare_dependency(
  link_with: cpmdc_baoab_lib,
  include_directories: inc,
  dependencies: [math_dep, rgsafemath_dep],
)
# Opt-in two-body DFT-D3 correction. A session does not call it.
cpmdc_d3_lib = static_library(
  'cpmdc_d3',
  'src/cpmdc_d3.c',
  include_directories: inc,
  c_args: common_c_args,
  dependencies: [math_dep, rgsafemath_dep],
  install: true,
)
cpmdc_d3_dep = declare_dependency(
  link_with: cpmdc_d3_lib,
  include_directories: inc,
  dependencies: [math_dep, rgsafemath_dep],
)
# Opt-in pair-distance histogram. A session does not call it.
cpmdc_rdf_lib = static_library(
  'cpmdc_rdf',
  'src/cpmdc_rdf.c',
  include_directories: inc,
  c_args: common_c_args,
  dependencies: [math_dep, rgsafemath_dep],
  install: true,
)
cpmdc_rdf_dep = declare_dependency(
  link_with: cpmdc_rdf_lib,
  include_directories: inc,
  dependencies: [math_dep, rgsafemath_dep],
)
# Opt-in climbing-image band force. A session does not call it.
cpmdc_neb_lib = static_library(
  'cpmdc_neb',
  'src/cpmdc_neb.c',
  include_directories: inc,
  c_args: common_c_args,
  dependencies: [math_dep, rgsafemath_dep],
  install: true,
)
cpmdc_neb_dep = declare_dependency(
  link_with: cpmdc_neb_lib,
  include_directories: inc,
  dependencies: [math_dep, rgsafemath_dep],
)
# Opt-in cutoff pair list. libcpmdc does not link it.
# linkcell is C++. Darwin looks up libc++; other systems look up libstdc++.
# The lookup is optional. A missing runtime uses the C++ linker.
# --exclude-libs is only for ld.bfd, ld.gold, ld.lld, and ld.mold.
nlist_deps = [linkcell_dep, math_dep]
if host_machine.system() == 'darwin'
  cxx_runtime = cc.find_library('c++', required: false)
else
  cxx_runtime = cc.find_library('stdc++', required: false)
endif
if cxx_runtime.found()
  nlist_deps += cxx_runtime
endif
nlist_link_args = []
if cc.get_linker_id() in ['ld.bfd', 'ld.gold', 'ld.lld', 'ld.mold']
  nlist_link_args += ['-Wl,--exclude-libs,ALL']
endif
nlist_link_language = 'c'
if not cxx_runtime.found()
  if add_languages('cpp', required: false, native: false)
    nlist_link_language = 'cpp'
  endif
endif
cpmdc_nlist_lib = shared_library(
  'cpmdc_nlist',
  'src/cpmdc_nlist.c',
  include_directories: inc,
  c_args: common_c_args,
  dependencies: nlist_deps,
  link_args: nlist_link_args,
  link_language: nlist_link_language,
  install: true,
  install_rpath: '',
  soversion: '0',
)
cpmdc_nlist_dep = declare_dependency(
  link_with: cpmdc_nlist_lib,
  include_directories: inc,
)
restart_tool_sources = ['tools/cpmdc_restart.c']
restart_tool_deps = [cpmdc_restart_dep]
cpmdc_restart_con_dep = disabler()
if get_option('with_readcon')
  readcon_proj = subproject(
    'readcon-core',
    default_options: [
      'default_library=static',
      'with_tests=false',
      'with_examples=false',
    ],
  )
  readcon_dep = readcon_proj.get_variable('readcon_dep')
  cpmdc_restart_con_lib = static_library(
    'cpmdc_restart_con',
    'tools/cpmdc_restart_con.c',
    include_directories: [inc, include_directories('tools')],
    dependencies: [cpmdc_restart_dep, readcon_dep, math_dep],
    c_args: common_c_args,
  )
  cpmdc_restart_con_dep = declare_dependency(
    link_with: cpmdc_restart_con_lib,
    include_directories: [inc, include_directories('tools')],
    dependencies: [cpmdc_restart_dep, readcon_dep, math_dep],
  )
  restart_tool_deps += [cpmdc_restart_con_dep]
else
  restart_tool_sources += ['tools/cpmdc_restart_con_stub.c']
endif
cpmdc_restart_exe = executable(
  'cpmdc-restart',
  restart_tool_sources,
  dependencies: restart_tool_deps,
  include_directories: [inc, include_directories('tools')],
  c_args: common_c_args,
  install: true,
)
# The i-PI client consumes libcpmdc through the public API and compiles the
# private cell-rank helper for parity with the library. The wheel ships the
# Python cpmdc-ipi instead.
cpmdc_ipi_exe = disabler()
if cc.has_header('sys/un.h')
  cpmdc_ipi_exe = executable(
    'cpmdc-ipi-c',
    ['tools/cpmdc_ipi.c', 'tools/ipi_extra.c', 'src/cpmdc_cell_rank.c'],
    link_with: cpmdc_shared,
    include_directories: include_directories('include', 'src', 'tools'),
    dependencies: [math_dep],
    c_args: common_c_args,
    install: not get_option('with_python'),
    install_rpath: install_exe_rpath,
  )
endif
# Stand-alone MDI engine for LAMMPS fix mdi/qm. The command state is
# tools/mdi/cpmdc_mdi.c and is tested without libmdi.
# MDI 1.4.40's CMake package exports the library and sets mdi_INCLUDE_DIR,
# but mdi_INCLUDE_DIRS is the empty INTERFACE_INCLUDE_DIRECTORIES.
# Meson follows that empty variable, so mdi.h is not on the compile line.
# has_header uses the dependency's include directories. When the header is
# missing, add mdi_INCLUDE_DIR (or the pkg-config includedir).
mdi_opt = get_option('with_mdi')
mdi_dep = dependency('mdi', required: mdi_opt)
cpmdc_mdi_exe = disabler()
mdi_header_ok = false
if mdi_dep.found()
  mdi_header_ok = cc.has_header('mdi.h', dependencies: mdi_dep)
  if not mdi_header_ok
    mdi_inc_list = mdi_dep.get_variable(
      cmake: 'mdi_INCLUDE_DIR',
      pkgconfig: 'includedir',
      default_value: '',
    )
    if mdi_inc_list == ''
      mdi_inc_list = mdi_dep.get_variable(
        cmake: 'mdi_INCLUDE_DIRS',
        default_value: '',
      )
    endif
    foreach mdi_one : mdi_inc_list.split(';')
      if not mdi_header_ok and mdi_one != '' and fs.is_dir(mdi_one)
        mdi_header_dep = declare_dependency(
          include_directories: include_directories(mdi_one),
        )
        if cc.has_header('mdi.h', dependencies: mdi_header_dep)
          mdi_dep = declare_dependency(
            dependencies: [mdi_dep, mdi_header_dep],
          )
          mdi_header_ok = true
          message(
            'mdi.h was missing from the mdi dependency; added ' + mdi_one,
          )
        endif
      endif
    endforeach
  endif
  if not mdi_header_ok and mdi_opt.enabled()
    error(
      'with_mdi was requested but mdi.h cannot be included from the found mdi library. Install the MDI headers, or set PKG_CONFIG_PATH to an mdi.pc whose includedir contains mdi.h.',
    )
  elif not mdi_header_ok
    warning(
      'mdi was found but mdi.h cannot be included, so cpmdc-mdi is not built',
    )
  endif
endif
if mdi_header_ok
  cpmdc_mdi_exe = executable(
    'cpmdc-mdi',
    ['tools/mdi/cpmdc_mdi_main.c', 'tools/mdi/cpmdc_mdi.c'],
    link_with: cpmdc_shared,
    include_directories: include_directories('include', 'tools/mdi'),
    dependencies: [mdi_dep, math_dep],
    c_args: common_c_args,
    install: not get_option('with_python'),
    install_rpath: install_exe_rpath,
  )
endif
# pair_style cpmdc, a LAMMPS plugin and another consumer of the public header
# only. It is compiled against the headers of the LAMMPS that loads it.
cpmdc_lammps_plugin = disabler()
lammps_plugin_opt = get_option('with_lammps_plugin')
if not lammps_plugin_opt.disabled() and not get_option('with_python')
  lammps_include = get_option('lammps_include')
  if lammps_include == ''
    lammps_probe = run_command(
      python,
      [
        '-c',
        'import os, lammps; print(os.path.join(os.path.dirname(lammps.__file__), "include", "lammps"))',
      ],
      check: false,
    )
    if lammps_probe.returncode() == 0
      lammps_include = lammps_probe.stdout().strip()
    endif
  endif
  have_cpp = add_languages('cpp', required: lammps_plugin_opt, native: false)
  lammps_plugin_ok = false
  if have_cpp and lammps_include != ''
    cpp = meson.get_compiler('cpp')
    mpi_cpp_dep = dependency('mpi', language: 'cpp', required: lammps_plugin_opt)
    lammps_inc_dep = declare_dependency(compile_args: ['-I' + lammps_include])
    lammps_plugin_ok = mpi_cpp_dep.found() and cpp.has_header(
      'pair.h',
      dependencies: [mpi_cpp_dep, lammps_inc_dep],
      args: '-std=c++17',
    )
  endif
  if lammps_plugin_ok
    cpmdc_lammps_plugin = shared_module(
      'cpmdcplugin',
      ['tools/lammps/pair_cpmdc.cpp', 'tools/lammps/cpmdc_plugin.cpp'],
      name_prefix: '',
      include_directories: include_directories('include'),
      link_with: cpmdc_shared,
      dependencies: [mpi_cpp_dep, lammps_inc_dep],
      override_options: ['cpp_std=c++17'],
      install: true,
      install_dir: get_option('libdir') / 'cpmdc',
      install_rpath: install_plugin_rpath,
    )
  elif lammps_plugin_opt.enabled()
    error(
      'with_lammps_plugin needs the LAMMPS headers: set -Dlammps_include, or install the lammps Python package',
    )
  endif
endif
# libcpmdc_gromacs serves the libcp2k C API that GROMACS' QM/MM module calls
# (GROMACS configured with -DGMX_CP2K=ON -DCP2K_DIR=<dir holding
# pkgconfig/libcp2k.pc>). It is a consumer of the public header only.
cpmdc_gromacs_lib = disabler()
if not get_option('with_gromacs_shim').disabled() and not get_option(
  'with_python',
)
  gromacs_c_args = common_c_args
  gromacs_deps = [math_dep, dl_dep]
  if mpi_c_dep.found()
    gromacs_c_args += ['-DCPMDC_GROMACS_MPI=1']
    gromacs_deps += [mpi_c_dep]
  endif
  cpmdc_gromacs_lib = shared_library(
    'cpmdc_gromacs',
    'tools/gromacs/cpmdc_gromacs.c',
    link_with: cpmdc_shared,
    include_directories: include_directories('include'),
    dependencies: gromacs_deps,
    c_args: gromacs_c_args,
    override_options: ['c_std=c11'],
    install: true,
    install_rpath: install_sibling_rpath,
  )
  install_headers('tools/gromacs/libcp2k.h', subdir: 'cpmdc' / 'gromacs')
  # GROMACS reads ${CP2K_DIR}/pkgconfig/libcp2k.pc: CP2K_DIR is
  # build/tools/gromacs here and <libdir>/cpmdc/gromacs once installed.
  subdir('tools/gromacs/pkgconfig')
endif
# pc files live in <libdir>/pkgconfig. Counting libdir components walks
# above the prefix for libdir '.' or a path that contains '..', and joining
# that prefix onto an absolute includedir writes the absolute path into the
# file. fs.relative_to from the pkgconfig directory matches install_exe_rpath.
pc_pkgdir = resolved_libdir / 'pkgconfig'
pc_prefix_rel = fs.relative_to(install_prefix, pc_pkgdir).replace('\\', '/')
pc_includedir_rel = fs.relative_to(resolved_includedir, pc_pkgdir).replace(
  '\\',
  '/',
)
pc_libdir_rel = fs.relative_to(resolved_libdir, pc_pkgdir).replace('\\', '/')
foreach rel : [pc_prefix_rel, pc_includedir_rel, pc_libdir_rel]
  if rel == '' or fs.is_absolute(rel) or rel.contains(':') or rel.contains('$')
    error(
      'cannot express a pkg-config path from ' + pc_pkgdir + ' (' + rel + ')',
    )
  endif
endforeach
pc_prefix = pc_prefix_rel == '.' ? '${pcfiledir}' : '${pcfiledir}/' + pc_prefix_rel
pc_includedir = pc_includedir_rel == '.' ? '${pcfiledir}' : '${pcfiledir}/' + pc_includedir_rel
pc_libdir = pc_libdir_rel == '.' ? '${pcfiledir}' : '${pcfiledir}/' + pc_libdir_rel
foreach pc_spec : [
  [
    'cpmdc-restart',
    'cpmdc_restart',
    'C reader and writer for CPMD RESTART files',
  ],
  [
    'cpmdc-damp',
    'cpmdc_damp',
    'Opt-in damped electronic dynamics',
  ],
  [
    'cpmdc-rattle',
    'cpmdc_rattle',
    'Opt-in RATTLE distance constraints',
  ],
  [
    'cpmdc-gle',
    'cpmdc_gle',
    'Opt-in generalized Langevin propagator',
  ],
  [
    'cpmdc-fire',
    'cpmdc_fire',
    'Opt-in FIRE ionic relaxation',
  ],
  [
    'cpmdc-lbfgs',
    'cpmdc_lbfgs',
    'Opt-in L-BFGS ionic step',
  ],
  [
    'cpmdc-bfgs',
    'cpmdc_bfgs',
    'Opt-in BFGS ionic relaxation',
  ],
  [
    'cpmdc-cg',
    'cpmdc_cg',
    'Opt-in conjugate gradient ionic step',
  ],
  [
    'cpmdc-steep',
    'cpmdc_steep',
    'Opt-in steepest descent ionic step',
  ],
  [
    'cpmdc-baoab',
    'cpmdc_baoab',
    'Opt-in BAOAB ionic step',
  ],
  [
    'cpmdc-d3',
    'cpmdc_d3',
    'Opt-in two-body DFT-D3 correction',
  ],
  [
    'cpmdc-rdf',
    'cpmdc_rdf',
    'Opt-in radial distribution histogram',
  ],
  [
    'cpmdc-neb',
    'cpmdc_neb',
    'Opt-in climbing-image band force',
  ],
  [
    'cpmdc',
    'cpmdc',
    'Stable C ABI for embedding CPMD',
  ],
]
  pc_conf = configuration_data()
  pc_conf.set('PREFIX', pc_prefix)
  pc_conf.set('INCLUDEDIR', pc_includedir)
  pc_conf.set('LIBDIR', pc_libdir)
  pc_conf.set('NAME', pc_spec[0])
  pc_conf.set('LIB', pc_spec[1])
  pc_conf.set('DESCRIPTION', pc_spec[2])
  pc_conf.set('VERSION', meson.project_version())
  # libcpmdc_rattle.a, libcpmdc_gle.a, libcpmdc_fire.a, libcpmdc_lbfgs.a,
  # libcpmdc_bfgs.a, libcpmdc_cg.a, libcpmdc_steep.a, libcpmdc_baoab.a,
  # libcpmdc_d3.a, libcpmdc_rdf.a, and libcpmdc_neb.a are static archives
  # that link librgsafemath.a.
  # `pkg-config --libs` prints Libs and omits Libs.private, so
  # -lrgsafemath and its system libraries are on Libs for them. MSVC has no
  # libm. The CMake targets skip m on the same compilers.
  fire_math = ''
  if (
    pc_spec[0] == 'cpmdc-rattle'
    or pc_spec[0] == 'cpmdc-gle'
    or pc_spec[0] == 'cpmdc-fire'
    or pc_spec[0] == 'cpmdc-lbfgs'
    or pc_spec[0] == 'cpmdc-bfgs'
    or pc_spec[0] == 'cpmdc-cg'
    or pc_spec[0] == 'cpmdc-steep'
    or pc_spec[0] == 'cpmdc-baoab'
    or pc_spec[0] == 'cpmdc-d3'
    or pc_spec[0] == 'cpmdc-rdf'
    or pc_spec[0] == 'cpmdc-neb'
  )
    if cc.get_argument_syntax() == 'msvc'
      fire_math = ' -lrgsafemath'
    elif host_machine.system() == 'linux'
      fire_math = ' -lrgsafemath -lpthread -ldl -lm'
    else
      fire_math = ' -lrgsafemath -lpthread -lm'
    endif
  endif
  pc_conf.set('LIBS_EXTRA', fire_math)
  configure_file(
    input: 'cmake/cpmdc.pc.in',
    output: pc_spec[0] + '.pc',
    configuration: pc_conf,
    install: true,
    install_dir: get_option('libdir') / 'pkgconfig',
    install_tag: 'devel',
  )
endforeach
cmake = import('cmake')
cmake.configure_package_config_file(
  name: 'cpmdc',
  input: 'cmake/cpmdcConfig.cmake.in',
  configuration: {
    'INCLUDEDIR': get_option('includedir'),
    'LIBDIR': get_option('libdir'),
  },
)
cmake.write_basic_package_version_file(
  name: 'cpmdc',
  version: meson.project_version(),
  compatibility: 'SameMajorVersion',
)

cpmdc_embed_shell_dep = declare_dependency(
  link_with: cpmdc_embed_shell,
  include_directories: inc,
  dependencies: cpmdc_params_deps + [
    rgsafemath_dep,
    cpmdc_apply_f_dep,
    quadmath_dep,
  ] + cpmd_mpi_dep,
  link_args: has_cpmd ? (
    cpmd_extra_objects + cpmd_link_multi + [
        '-Wl,--start-group',
      cpmd_root / 'lib' / 'libcpmd.a',
      '-Wl,--end-group',
      ] + cpmd_archive_math_libs
  ) : [],
)

if get_option('with_tests')
  test(
    'shared-library-no-test-fault-hooks',
    python,
    args: [files('tests/test_no_fault_hooks.py'), cpmdc_shared.full_path()],
    depends: cpmdc_shared,
    suite: ['abi', 'inventory'],
  )
  csvr_test = executable(
    'test_csvr',
    'tests/test_csvr.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [math_dep, rgsafemath_dep],
    link_with: cpmdc_csvr_static,
  )
  test('csvr', csvr_test, suite: 'csvr')
  langevin_test = executable(
    'test_langevin',
    'tests/test_langevin.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: math_dep,
    link_with: cpmdc_langevin_static,
  )
  test(
    'langevin',
    langevin_test,
    args: [cpmdc_shared.full_path()],
    depends: cpmdc_shared,
    suite: 'langevin',
  )
  fire_test = executable(
    'test_fire',
    'tests/test_fire.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [cpmdc_fire_dep],
  )
  test(
    'fire-ions',
    fire_test,
    args: [cpmdc_shared.full_path()],
    depends: cpmdc_shared,
    suite: 'fire',
  )
  lbfgs_test = executable(
    'test_lbfgs',
    'tests/test_lbfgs.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [cpmdc_lbfgs_dep],
  )
  test(
    'lbfgs-ions',
    lbfgs_test,
    args: [cpmdc_shared.full_path()],
    depends: cpmdc_shared,
    suite: 'lbfgs',
  )
  bfgs_test = executable(
    'test_bfgs',
    'tests/test_bfgs.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [cpmdc_bfgs_dep],
  )
  test(
    'bfgs-ions',
    bfgs_test,
    args: [cpmdc_shared.full_path()],
    depends: cpmdc_shared,
    suite: 'bfgs',
  )
  cg_test = executable(
    'test_cg',
    'tests/test_cg.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [cpmdc_cg_dep],
  )
  test(
    'cg-ions',
    cg_test,
    args: [cpmdc_shared.full_path()],
    depends: cpmdc_shared,
    suite: 'cg',
  )
  steep_test = executable(
    'test_steep',
    'tests/test_steep.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [cpmdc_steep_dep],
  )
  test(
    'steep-ions',
    steep_test,
    args: [cpmdc_shared.full_path()],
    depends: cpmdc_shared,
    suite: 'steep',
  )
  baoab_test = executable(
    'test_baoab',
    'tests/test_baoab.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [cpmdc_baoab_dep],
  )
  test(
    'baoab-ions',
    baoab_test,
    args: [cpmdc_shared.full_path()],
    depends: cpmdc_shared,
    suite: 'baoab',
  )
  d3_test = executable(
    'test_d3',
    'tests/test_d3.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [cpmdc_d3_dep],
  )
  test(
    'd3-dispersion',
    d3_test,
    args: [cpmdc_shared.full_path()],
    depends: cpmdc_shared,
    suite: 'd3',
  )
  rdf_test = executable(
    'test_rdf',
    'tests/test_rdf.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [cpmdc_rdf_dep],
  )
  test(
    'rdf-histogram',
    rdf_test,
    args: [cpmdc_shared.full_path()],
    depends: cpmdc_shared,
    suite: 'rdf',
  )
  neb_test = executable(
    'test_neb',
    'tests/test_neb.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [cpmdc_neb_dep],
  )
  test(
    'neb-force',
    neb_test,
    args: [cpmdc_shared.full_path()],
    depends: cpmdc_shared,
    suite: 'neb',
  )
  nlist_test = executable(
    'test_nlist',
    'tests/test_nlist.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [cpmdc_nlist_dep, math_dep],
  )
  test(
    'nlist-pairs',
    nlist_test,
    suite: 'nlist',
  )
  langevin_bench_lib = static_library(
    'cpmdc_langevin_bench',
    'src/cpmdc_langevin.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: math_dep,
    override_options: ['optimization=2'],
  )
  langevin_bench = executable(
    'cpmdc-langevin-bench',
    'bench/langevin_ions.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: math_dep,
    link_with: langevin_bench_lib,
    override_options: ['optimization=2'],
    install: false,
  )
  baoab_bench_lib = static_library(
    'cpmdc_baoab_bench',
    'src/cpmdc_baoab.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [math_dep, rgsafemath_dep],
    override_options: ['optimization=2'],
  )
  baoab_bench = executable(
    'cpmdc-baoab-bench',
    'bench/baoab_ions.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [math_dep, rgsafemath_dep],
    link_with: baoab_bench_lib,
    override_options: ['optimization=2'],
    install: false,
  )
  d3_bench_lib = static_library(
    'cpmdc_d3_bench',
    'src/cpmdc_d3.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [math_dep, rgsafemath_dep],
    override_options: ['optimization=2'],
  )
  d3_bench = executable(
    'cpmdc-d3-bench',
    'bench/d3_dispersion.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [math_dep, rgsafemath_dep],
    link_with: d3_bench_lib,
    override_options: ['optimization=2'],
    install: false,
  )
  rdf_bench_lib = static_library(
    'cpmdc_rdf_bench',
    'src/cpmdc_rdf.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [math_dep, rgsafemath_dep],
    override_options: ['optimization=2'],
  )
  rdf_bench = executable(
    'cpmdc-rdf-bench',
    'bench/rdf_pairs.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [math_dep, rgsafemath_dep],
    link_with: rdf_bench_lib,
    override_options: ['optimization=2'],
    install: false,
  )
  neb_bench_lib = static_library(
    'cpmdc_neb_bench',
    'src/cpmdc_neb.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [math_dep, rgsafemath_dep],
    override_options: ['optimization=2'],
  )
  neb_bench = executable(
    'cpmdc-neb-bench',
    'bench/neb_force.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [math_dep, rgsafemath_dep],
    link_with: neb_bench_lib,
    override_options: ['optimization=2'],
    install: false,
  )
  csvr_bench_lib = static_library(
    'cpmdc_csvr_bench',
    'src/cpmdc_csvr.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [math_dep, rgsafemath_dep],
    override_options: ['optimization=2'],
  )
  csvr_bench = executable(
    'cpmdc-csvr-bench',
    'bench/csvr_scale.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [math_dep, rgsafemath_dep],
    link_with: csvr_bench_lib,
    override_options: ['optimization=2'],
    install: false,
  )
  geometry_test = executable(
    'test_geometry_rmsd',
    ['tests/test_geometry_rmsd.c', 'src/cpmdc_geometry.c'],
    include_directories: inc,
    dependencies: [minimage_dep, math_dep],
  )
  test('geometry-rmsd', geometry_test)
  # dsyev is in OpenBLAS, or in liblapack beside libblas.
  linalg_dep = cc.find_library('openblas', required: false)
  if linalg_dep.found()
    linalg_deps = [linalg_dep]
  else
    linalg_deps = [
      cc.find_library('lapack', required: true),
      cc.find_library('blas', required: true),
    ]
  endif
  cp_rattle_test = executable(
    'test_cp_rattle',
    ['tests/test_cp_rattle.c', 'src/cpmdc_cp.c'],
    include_directories: inc,
    dependencies: [math_dep, rgsafemath_dep] + linalg_deps,
    c_args: common_c_args,
  )
  test(
    'cp-rattle',
    cp_rattle_test,
    args: [meson.current_source_dir() / 'tests/force_input_water.capnp.txt'],
  )
  cp_rattle_bench = executable(
    'cp-rattle',
    ['bench/cp_rattle.c', 'src/cpmdc_cp.c'],
    include_directories: inc,
    dependencies: [math_dep, rgsafemath_dep],
    c_args: common_c_args,
    override_options: ['optimization=2'],
  )
  damp_electrons_test = executable(
    'test_damp_electrons',
    'tests/test_damp_electrons.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [cpmdc_damp_dep],
  )
  test(
    'damp-electrons',
    damp_electrons_test,
    args: [cpmdc_shared.full_path()],
    depends: cpmdc_shared,
    suite: ['damp'],
  )
  rattle_test = executable(
    'test_rattle',
    'tests/test_rattle.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [cpmdc_rattle_dep],
  )
  test(
    'rattle-distances',
    rattle_test,
    args: [cpmdc_shared.full_path()],
    depends: cpmdc_shared,
    suite: ['rattle'],
  )
  gle_test = executable(
    'test_gle',
    'tests/test_gle.c',
    include_directories: inc,
    c_args: common_c_args,
    dependencies: [cpmdc_gle_dep],
  )
  test(
    'gle-propagator',
    gle_test,
    args: [cpmdc_shared.full_path()],
    depends: cpmdc_shared,
    suite: ['gle'],
  )
  warm_selector_source = custom_target(
    'warm-selector-source',
    input: 'tools/opencpmd_embed_rwfopt.patch',
    output: 'warm_selector.F90',
    command: [
      python,
      files('tests/extract_warm_selector.py'),
      '@INPUT@',
      '@OUTPUT@',
    ],
  )
  warm_selector_test = executable(
    'test_warm_selector',
    [
      warm_selector_source,
      'tests/test_warm_selector.F90',
      'src/cpmdc_geometry.c',
    ],
    include_directories: inc,
    dependencies: [minimage_dep, math_dep],
  )
  test('warm-selector', warm_selector_test)
  test(
    'warm-selector-abi',
    python,
    args: [
      files('tests/test_warm_selector_abi.py'),
      warm_selector_source,
      meson.current_build_dir() / 'warm-selector-abi',
    ] + fc.cmd_array(),
    depends: warm_selector_source,
  )
  # The restart source is compiled into the test with the publication hook
  # defined, so the suite can swap a symlink between realpath and the
  # fallback walk. The installed library is built without that seam.
  restart_test_exe = executable(
    'test_cpmd_restart',
    ['tests/test_cpmd_restart.c', 'src/cpmdc_restart.c'],
    include_directories: inc,
    c_args: common_c_args + ['-DCPMDC_RESTART_TEST_HOOK'],
  )
  test(
    'restart-file',
    restart_test_exe,
    suite: ['restart'],
    args: [meson.current_source_dir() / 'tests/restart_geo1.bin'],
  )
  # A macro the active platform branch never expands is dead code.
  cc_cmd = cc.cmd_array()
  if host_machine.system() != 'windows' and cc_cmd.length() == 1 and cc.has_argument(
    '-Wunused-macros',
  )
    test(
      'restart-unused-macros',
      find_program(cc_cmd[0]),
      args: [
        '-std=c11',
        '-fsyntax-only',
        '-DCPMDC_STATIC',
        '-Werror=unused-macros',
        '-I' + meson.current_source_dir() / 'include',
        '-I' + meson.current_source_dir() / 'src',
        meson.current_source_dir() / 'src/cpmdc_restart.c',
      ],
      suite: ['restart'],
    )
  endif
  if get_option('with_readcon')
    test(
      'restart-con-golden',
      executable(
        'test_cpmd_restart_con',
        'tests/test_cpmd_restart_con.c',
        dependencies: [cpmdc_restart_con_dep],
        include_directories: [inc, include_directories('tools')],
        c_args: common_c_args,
      ),
      suite: ['restart-con'],
      args: [
        meson.current_source_dir() / 'tests/golden/restart_water.con',
        cpmdc_restart_exe.full_path(),
      ],
      timeout: 120,
    )
  endif
  encode = [
    python,
    meson.current_source_dir() / 'tests/encode_capnp.py',
    capnp,
    meson.current_source_dir() / 'schema/Potentials.capnp',
  ]

  cpmd_parser_params_bin = custom_target(
    'cpmd_parser_params_bin',
    input: 'tests/cpmd_params_parser.capnp.txt',
    output: 'cpmd_params_parser.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  cpmd_session_alt_params_bin = custom_target(
    'cpmd_session_alt_params_bin',
    input: 'tests/cpmd_params_session_alt.capnp.txt',
    output: 'cpmd_params_session_alt.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  cpmd_set_params_bin = custom_target(
    'cpmd_set_params_bin',
    input: 'tests/params_set_directives.capnp.txt',
    output: 'params_set_directives.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  force_input_step_a_bin = custom_target(
    'force_input_step_a_bin',
    input: 'tests/force_input_step_a.capnp.txt',
    output: 'force_input_step_a.bin',
    command: encode + ['ForceInput', '@INPUT@', '@OUTPUT@'],
  )
  force_input_step_ev_bin = custom_target(
    'force_input_step_ev_bin',
    input: 'tests/force_input_step_ev.capnp.txt',
    output: 'force_input_step_ev.bin',
    command: encode + ['ForceInput', '@INPUT@', '@OUTPUT@'],
  )
  force_input_step_species_bin = custom_target(
    'force_input_step_species_bin',
    input: 'tests/force_input_step_changed_species.capnp.txt',
    output: 'force_input_step_changed_species.bin',
    command: encode + ['ForceInput', '@INPUT@', '@OUTPUT@'],
  )
  water_params_bin = custom_target(
    'water_params_bin',
    input: 'tests/water_blyp_params.capnp.txt',
    output: 'water_blyp_params.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  water_embedding_params_bin = custom_target(
    'water_embedding_params_bin',
    input: 'tests/water_blyp_embedding_params.capnp.txt',
    output: 'water_blyp_embedding_params.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  water_external_potential_bin = custom_target(
    'water_external_potential_bin',
    input: 'tests/water_blyp_external_potential.capnp.txt',
    output: 'water_blyp_external_potential.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  water_external_potential_add_bin = custom_target(
    'water_external_potential_add_bin',
    input: 'tests/water_blyp_external_potential_add.capnp.txt',
    output: 'water_blyp_external_potential_add.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  water_blyp_aspc_params_bin = custom_target(
    'water_blyp_aspc_params_bin',
    input: 'tests/water_blyp_aspc_params.capnp.txt',
    output: 'water_blyp_aspc_params.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  water_force_bin = custom_target(
    'water_force_bin',
    input: 'tests/force_input_water.capnp.txt',
    output: 'force_input_water.bin',
    command: encode + ['ForceInput', '@INPUT@', '@OUTPUT@'],
  )
  water_periodic_params_bin = custom_target(
    'water_periodic_params_bin',
    input: 'tests/water_blyp_periodic_params.capnp.txt',
    output: 'water_blyp_periodic_params.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  effective_top_params_bin = custom_target(
    'effective_top_params_bin',
    input: 'tests/params_effective_config_top.capnp.txt',
    output: 'params_effective_config_top.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  effective_section_params_bin = custom_target(
    'effective_section_params_bin',
    input: 'tests/params_effective_config_sections.capnp.txt',
    output: 'params_effective_config_sections.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  effective_xc_top_params_bin = custom_target(
    'effective_xc_top_params_bin',
    input: 'tests/params_effective_config_xc_top.capnp.txt',
    output: 'params_effective_config_xc_top.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  effective_xc_section_params_bin = custom_target(
    'effective_xc_section_params_bin',
    input: 'tests/params_effective_config_xc_sections.capnp.txt',
    output: 'params_effective_config_xc_sections.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  method_raw_dft_params_bin = custom_target(
    'method_raw_dft_params_bin',
    input: 'tests/params_method_raw_dft.capnp.txt',
    output: 'params_method_raw_dft.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  method_generic_system_params_bin = custom_target(
    'method_generic_system_params_bin',
    input: 'tests/params_method_generic_system.capnp.txt',
    output: 'params_method_generic_system.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  method_set_charge_params_bin = custom_target(
    'method_set_charge_params_bin',
    input: 'tests/params_method_set_charge.capnp.txt',
    output: 'params_method_set_charge.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  atoms_silicon_params_bin = custom_target(
    'atoms_silicon_params_bin',
    input: 'tests/params_atoms_silicon.capnp.txt',
    output: 'params_atoms_silicon.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  atoms_default_directives_params_bin = custom_target(
    'atoms_default_directives_params_bin',
    input: 'tests/params_atoms_default_directives.capnp.txt',
    output: 'params_atoms_default_directives.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  runtime_params_bin = has_cpmd ? water_params_bin : cpmd_parser_params_bin

  test(
    'stub-abi',
    executable(
      'test_stub_abi',
      'tests/test_stub_abi.c',
      dependencies: [cpmdc_stub_dep, cmocka_dep],
      include_directories: inc,
      c_args: common_c_args + capnp_generated_c_args,
    ),
    suite: ['stub'],
  )
  if mpi_c_dep.found()
    adopt_comm_stub = executable(
      'test_adopt_comm_stub',
      'tests/test_adopt_comm_mpi.c',
      dependencies: [cpmdc_stub_dep, mpi_c_dep],
      include_directories: inc,
      c_args: common_c_args + ['-DCPMDC_TEST_STUB=1'],
    )
    test(
      'adopt-comm-stub',
      python,
      args: [run_mpi_test, '4', adopt_comm_stub.full_path()],
      depends: [adopt_comm_stub],
      suite: ['stub', 'mpi'],
      timeout: 180,
      is_parallel: false,
    )
    adopt_comm_shell = executable(
      'test_adopt_comm_shell',
      'tests/test_adopt_comm_mpi.c',
      dependencies: [cpmdc_embed_shell_dep, mpi_c_dep],
      include_directories: inc,
      c_args: common_c_args + (has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []),
    )
    test(
      'adopt-comm-shell',
      python,
      args: [
        run_mpi_test,
        '4',
        adopt_comm_shell.full_path(),
        cpmd_parser_params_bin.full_path(),
      ],
      depends: [adopt_comm_shell, cpmd_parser_params_bin],
      suite: has_cpmd ? ['mpi', 'embed', 'opencpmd'] : ['mpi', 'embed'],
      timeout: 180,
      is_parallel: false,
    )
    bind_calculator_stub = executable(
      'test_bind_calculator_stub',
      'tests/test_bind_calculator_mpi.c',
      dependencies: [cpmdc_stub_dep, mpi_c_dep],
      include_directories: inc,
      c_args: common_c_args + ['-DCPMDC_TEST_STUB=1'],
    )
    test(
      'bind-calculator-stub',
      python,
      args: [run_mpi_test, '4', bind_calculator_stub.full_path()],
      depends: [bind_calculator_stub],
      suite: ['stub', 'mpi'],
      timeout: 180,
      is_parallel: false,
    )
    bind_calculator_shell = executable(
      'test_bind_calculator_shell',
      'tests/test_bind_calculator_mpi.c',
      dependencies: [cpmdc_embed_shell_dep, mpi_c_dep],
      include_directories: inc,
      c_args: common_c_args + (has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []),
    )
    test(
      'bind-calculator-shell',
      python,
      args: [run_mpi_test, '4', bind_calculator_shell.full_path()],
      depends: [bind_calculator_shell],
      suite: has_cpmd ? ['mpi', 'embed', 'opencpmd'] : ['mpi', 'embed'],
      timeout: 180,
      is_parallel: false,
    )
    orbital_limit_agree = executable(
      'test_orbital_limit_agree_mpi',
      'tests/test_orbital_limit_agree_mpi.c',
      dependencies: [cpmdc_embed_shell_dep, mpi_c_dep],
      include_directories: inc,
      c_args: common_c_args + (has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []),
    )
    test(
      'orbital-limit-agree-mpi',
      python,
      args: [
        run_mpi_test,
        '2',
        orbital_limit_agree.full_path(),
        runtime_params_bin.full_path(),
        force_input_step_a_bin.full_path(),
      ],
      depends: [orbital_limit_agree, runtime_params_bin, force_input_step_a_bin],
      suite: has_cpmd ? ['mpi', 'embed', 'opencpmd'] : ['mpi', 'embed'],
      timeout: has_cpmd ? 660 : 120,
      is_parallel: false,
    )
    tipri_every_agree = executable(
      'test_tipri_every_agree_mpi',
      'tests/test_tipri_every_agree_mpi.c',
      dependencies: [cpmdc_embed_shell_dep, mpi_c_dep],
      include_directories: inc,
      c_args: common_c_args + (has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []),
    )
    test(
      'tipri-every-agree-mpi',
      python,
      args: [run_mpi_test, '2', tipri_every_agree.full_path()],
      depends: [tipri_every_agree],
      suite: has_cpmd ? ['mpi', 'embed', 'opencpmd'] : ['mpi', 'embed'],
      timeout: 120,
      is_parallel: false,
    )
    periodic_cell_mpi = executable(
      'test_periodic_cell_mpi',
      'tests/test_periodic_cell_mpi.c',
      dependencies: [cpmdc_embed_shell_dep, mpi_c_dep, math_dep],
      include_directories: [inc] + cpmdc_params_includes,
      c_args: common_c_args + capnp_generated_c_args + (
        has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []
      ),
    )
    test(
      'periodic-cell-mpi',
      python,
      args: [
        run_mpi_test,
        '2',
        periodic_cell_mpi.full_path(),
        water_periodic_params_bin.full_path(),
      ],
      depends: [periodic_cell_mpi, water_periodic_params_bin],
      suite: has_cpmd ? ['mpi', 'embed', 'opencpmd'] : ['mpi', 'embed'],
      timeout: has_cpmd ? 240 : 60,
      is_parallel: false,
    )
    orbital_divergence = executable(
      'test_orbital_divergence_mpi',
      'tests/test_orbital_divergence_mpi.c',
      dependencies: [cpmdc_embed_shell_dep, mpi_c_dep],
      include_directories: inc,
      c_args: common_c_args + (has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []),
    )
    test(
      'orbital-divergence-mpi',
      python,
      args: [
        run_mpi_test,
        '--timeout',
        has_cpmd ? '240' : '45',
        '2',
        orbital_divergence.full_path(),
        runtime_params_bin.full_path(),
      ],
      depends: [orbital_divergence, runtime_params_bin],
      suite: has_cpmd ? ['mpi', 'embed', 'opencpmd'] : ['mpi', 'embed'],
      timeout: has_cpmd ? 300 : 90,
      is_parallel: false,
    )
    # The reference evaluator gives exact per-rank values to compare against.
    if not has_cpmd
      rank_consensus = executable(
        'test_rank_consensus_mpi',
        'tests/test_rank_consensus_mpi.c',
        dependencies: [cpmdc_embed_shell_dep, mpi_c_dep, math_dep],
        include_directories: inc,
        c_args: common_c_args,
      )
      test(
        'rank-consensus',
        python,
        args: [
          run_mpi_test,
          '4',
          rank_consensus.full_path(),
          cpmd_parser_params_bin.full_path(),
        ],
        depends: [rank_consensus, cpmd_parser_params_bin],
        suite: ['mpi', 'embed'],
        timeout: 180,
        is_parallel: false,
      )
      cold_setup_stop = executable(
        'test_cold_setup_stop_mpi',
        'tests/test_cold_setup_stop_mpi.c',
        dependencies: [cpmdc_embed_shell_dep, mpi_c_dep],
        include_directories: inc,
        c_args: common_c_args,
      )
      test(
        'cold-setup-stop-mpi',
        python,
        args: [
          run_mpi_test,
          '--timeout',
          '20',
          '2',
          cold_setup_stop.full_path(),
          cpmd_parser_params_bin.full_path(),
        ],
        depends: [cold_setup_stop, cpmd_parser_params_bin],
        suite: ['mpi', 'embed'],
        timeout: 60,
        is_parallel: false,
      )
    endif
  endif
  test(
    'capabilities-cmocka',
    executable(
      'test_capabilities_cmocka',
      ['tests/test_capabilities_cmocka.c', 'src/cpmdc_capabilities.c'] + cpmdc_params_sources,
      dependencies: [cpmdc_stub_dep, cmocka_dep] + cpmdc_params_deps,
      include_directories: [inc] + cpmdc_params_includes,
      c_args: common_c_args + capnp_generated_c_args,
    ),
    suite: ['stub', 'abi'],
  )
  test(
    'stub-abi-symbol-coverage',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_stub_abi_symbol_coverage.py',
      meson.current_source_dir(),
    ],
    suite: ['stub', 'abi', 'inventory'],
  )

  test(
    'public-header-features',
    executable(
      'test_public_header_features',
      'tests/test_public_header_features.c',
      dependencies: [cpmdc_embed_shell_dep],
      include_directories: inc,
      c_args: common_c_args,
    ),
    suite: ['abi'],
  )

  test(
    'params-render-cmocka',
    executable(
      'test_params_render_cmocka',
      'tests/cmocka/test_params_render_cmocka.c',
      dependencies: [cmocka_dep] + cpmdc_params_deps,
      include_directories: [inc] + cpmdc_params_includes,
      sources: cpmdc_params_sources,
      c_args: common_c_args + capnp_generated_c_args,
    ),
    args: [cpmd_parser_params_bin.full_path()],
    depends: [cpmd_parser_params_bin],
    suite: ['cmocka', 'capnp'],
  )

  test(
    'set-directives-render-cmocka',
    executable(
      'test_set_directives_render',
      'tests/cmocka/test_set_directives_render.c',
      dependencies: [cmocka_dep] + cpmdc_params_deps,
      include_directories: [inc] + cpmdc_params_includes,
      sources: cpmdc_params_sources + ['src/cpmdc_features.c'],
      c_args: common_c_args + capnp_generated_c_args,
    ),
    args: [cpmd_set_params_bin.full_path()],
    depends: [cpmd_set_params_bin],
    suite: ['cmocka', 'capnp', 'params'],
  )

  test(
    'force-input-size',
    executable(
      'test_force_input_size',
      'tests/test_force_input_size.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep],
      include_directories: [inc] + cpmdc_params_includes,
      c_args: common_c_args + capnp_generated_c_args,
    ),
    args: [
      force_input_step_a_bin.full_path(),
      force_input_step_ev_bin.full_path(),
    ],
    depends: [force_input_step_a_bin, force_input_step_ev_bin],
    suite: ['capnp', 'socket'],
  )

  test(
    'effective-config',
    executable(
      'test_effective_config',
      'tests/test_effective_config.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep, math_dep],
      include_directories: inc,
      c_args: common_c_args + capnp_generated_c_args,
    ),
    args: [
      effective_xc_top_params_bin.full_path(),
      effective_xc_section_params_bin.full_path(),
      force_input_step_a_bin.full_path(),
      method_raw_dft_params_bin.full_path(),
      method_generic_system_params_bin.full_path(),
      method_set_charge_params_bin.full_path(),
    ],
    depends: [
      effective_xc_top_params_bin,
      effective_xc_section_params_bin,
      force_input_step_a_bin,
      method_raw_dft_params_bin,
      method_generic_system_params_bin,
      method_set_charge_params_bin,
    ],
    suite: ['e2e', 'cmocka', 'params'],
    timeout: has_cpmd ? 900 : 30,
  )

  test(
    'atoms-symbols',
    executable(
      'test_atoms_symbols',
      'tests/test_atoms_symbols.c',
      dependencies: [cmocka_dep] + cpmdc_params_deps,
      include_directories: [inc] + cpmdc_params_includes,
      sources: cpmdc_params_sources,
      c_args: common_c_args + capnp_generated_c_args,
    ),
    args: [
      atoms_silicon_params_bin.full_path(),
      atoms_default_directives_params_bin.full_path(),
    ],
    depends: [
      atoms_silicon_params_bin,
      atoms_default_directives_params_bin,
    ],
    suite: ['cmocka', 'params'],
  )

  test(
    'deck-scalars',
    executable(
      'test_deck_scalars',
      'tests/test_deck_scalars.c',
      dependencies: [cmocka_dep, math_dep] + cpmdc_params_deps,
      include_directories: [inc] + cpmdc_params_includes,
      sources: cpmdc_params_sources,
      c_args: common_c_args + capnp_generated_c_args,
    ),
    suite: ['cmocka', 'params'],
  )

  test(
    'extrap-scheme-deck',
    executable(
      'test_extrap_scheme_deck',
      'tests/test_extrap_scheme_deck.c',
      dependencies: [math_dep] + cpmdc_params_deps,
      include_directories: [inc] + cpmdc_params_includes,
      sources: cpmdc_params_sources,
      c_args: common_c_args + capnp_generated_c_args,
    ),
    suite: ['params'],
  )

  test(
    'session-socket',
    executable(
      'test_session_socket',
      'tests/test_session_socket.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep],
      include_directories: [inc] + cpmdc_params_includes,
      c_args: common_c_args + (has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []),
    ),
    args: [
      runtime_params_bin.full_path(),
      force_input_step_a_bin.full_path(),
      force_input_step_ev_bin.full_path(),
      force_input_step_species_bin.full_path(),
      cpmd_session_alt_params_bin.full_path(),
    ],
    depends: [
      runtime_params_bin,
      force_input_step_a_bin,
      force_input_step_ev_bin,
      force_input_step_species_bin,
      cpmd_session_alt_params_bin,
    ],
    suite: ['capnp', 'socket'],
    timeout: 300,
  )
  example_host_step = executable(
    'example_host_step',
    'examples/host_step.c',
    dependencies: [cpmdc_embed_shell_dep],
    include_directories: inc,
    c_args: common_c_args + capnp_generated_c_args,
  )
  test(
    'example-host-step',
    example_host_step,
    args: [
      runtime_params_bin.full_path(),
      force_input_step_a_bin.full_path(),
    ],
    depends: [runtime_params_bin, force_input_step_a_bin],
    suite: ['examples', 'e2e'],
    timeout: 300,
  )

  test(
    'embed-shell-library',
    executable(
      'test_embed_shell',
      'tests/test_embed_shell.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep],
      include_directories: inc,
      c_args: common_c_args + (has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []),
    ),
    suite: ['embed'],
  )
  test(
    'shared-dlopen-abi',
    executable(
      'test_shared_dlopen_abi',
      'tests/test_shared_dlopen_abi.c',
      dependencies: [dl_dep],
      include_directories: inc,
      c_args: common_c_args + (has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []),
    ),
    args: [cpmdc_shared.full_path()],
    depends: [cpmdc_shared],
    suite: ['embed', 'dlopen'],
  )
  if 'address' in get_option('b_sanitize').split(',')
    dlopen_leak_ctor = shared_module(
      'test_dlopen_leak_ctor',
      'tests/test_dlopen_leak_ctor.c',
      c_args: common_c_args,
    )
    dlopen_leak_driver = executable(
      'test_dlopen_leak_driver',
      'tests/test_dlopen_leak_driver.c',
      dependencies: [dl_dep],
      c_args: common_c_args,
    )
    test(
      'dlopen-leak',
      python,
      args: [
        meson.current_source_dir() / 'tests/test_dlopen_leak.py',
        dlopen_leak_driver.full_path(),
        dlopen_leak_ctor.full_path(),
      ],
      depends: [dlopen_leak_driver, dlopen_leak_ctor],
      suite: ['embed', 'dlopen'],
    )
  endif

  # E2E suites use the deterministic reference PEF or the linked OpenCPMD runtime.
  e2e_single_point_exe = executable(
    'test_e2e_single_point',
    'tests/test_e2e_single_point.c',
    dependencies: [cpmdc_embed_shell_dep, cmocka_dep, math_dep],
    include_directories: [inc] + cpmdc_params_includes,
    c_args: common_c_args,
  )
  test(
    'e2e-single-point',
    e2e_single_point_exe,
    args: [
      runtime_params_bin.full_path(),
      force_input_step_a_bin.full_path(),
    ],
    depends: [runtime_params_bin, force_input_step_a_bin],
    suite: ['e2e', 'cmocka'],
    timeout: 300,
  )
  test(
    'e2e-set-directives-session',
    e2e_single_point_exe,
    args: [
      cpmd_set_params_bin.full_path(),
      force_input_step_a_bin.full_path(),
    ],
    depends: [cpmd_set_params_bin, force_input_step_a_bin],
    suite: ['e2e', 'cmocka', 'params'],
    timeout: 300,
  )

  test(
    'e2e-optimizer-session',
    executable(
      'test_e2e_optimizer_session',
      'tests/test_e2e_optimizer_session.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep, math_dep],
      include_directories: inc,
      c_args: common_c_args,
    ),
    args: [
      runtime_params_bin.full_path(),
      force_input_step_a_bin.full_path(),
      force_input_step_ev_bin.full_path(),
      force_input_step_species_bin.full_path(),
    ],
    depends: [
      runtime_params_bin,
      force_input_step_a_bin,
      force_input_step_ev_bin,
      force_input_step_species_bin,
    ],
    suite: ['e2e', 'cmocka'],
    timeout: 300,
  )

  water_maxiter2_session_params_bin = custom_target(
    'water_maxiter2_session_params_bin',
    input: 'tests/water_blyp_maxiter2_params.capnp.txt',
    output: 'water_blyp_maxiter2_session_params.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  session_orbital_key_sources = ['tests/test_session_orbital_keys.c']
  if has_cpmd
    session_orbital_key_sources += ['tests/park_partial_orbitals.F90']
  endif
  test(
    'session-orbital-keys',
    executable(
      'test_session_orbital_keys',
      session_orbital_key_sources,
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep, math_dep],
      include_directories: inc,
      c_args: common_c_args + (has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []),
      fortran_args: cpmd_embed_f_args,
    ),
    args: [
      runtime_params_bin.full_path(),
      water_maxiter2_session_params_bin.full_path(),
    ],
    depends: [runtime_params_bin, water_maxiter2_session_params_bin],
    suite: ['e2e', 'cmocka'],
    timeout: has_cpmd ? 1800 : 900,
  )

  test(
    'session-result-controls',
    executable(
      'test_session_result_controls',
      'tests/test_session_result_controls.c',
      dependencies: [cpmdc_embed_shell_dep, math_dep],
      include_directories: inc,
      c_args: common_c_args,
    ),
    args: [runtime_params_bin.full_path()],
    depends: [runtime_params_bin],
    suite: ['e2e', 'abi'],
    timeout: 300,
  )

  params_escape_bin = custom_target(
    'params_escape_bin',
    input: 'tests/params_escape_generic.capnp.txt',
    output: 'params_escape_generic.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_raw_periodic_bin = custom_target(
    'params_raw_periodic_bin',
    input: 'tests/params_raw_periodic_block.capnp.txt',
    output: 'params_raw_periodic_block.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  energy_components_exe = executable(
    'test_energy_components',
    'tests/test_energy_components.c',
    dependencies: [cpmdc_embed_shell_dep, cmocka_dep, math_dep],
    include_directories: [inc, include_directories('src')],
    c_args: common_c_args + (has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []),
  )

  extended_surface_exe = executable(
    'test_extended_surface',
    'tests/test_extended_surface.c',
    dependencies: [cpmdc_embed_shell_dep, cmocka_dep, math_dep],
    include_directories: [inc] + cpmdc_params_includes,
    c_args: common_c_args,
  )
  test(
    'extended-surface',
    extended_surface_exe,
    args: [runtime_params_bin.full_path(), force_input_step_a_bin.full_path()],
    depends: [runtime_params_bin, force_input_step_a_bin],
    suite: ['abi', 'params', 'cmocka'],
    timeout: has_cpmd or has_sanitize ? 300 : 30,
  )

  test(
    'energy-components',
    energy_components_exe,
    args: [
      runtime_params_bin.full_path(),
      force_input_step_a_bin.full_path(),
    ],
    depends: [runtime_params_bin, force_input_step_a_bin],
    suite: ['e2e', 'cmocka', 'params'],
    timeout: 300,
  )

  test(
    'last-error',
    executable(
      'test_last_error',
      'tests/test_last_error.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep],
      include_directories: inc,
      c_args: common_c_args + (has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []),
    ),
    args: [
      cpmd_parser_params_bin.full_path(),
      force_input_step_a_bin.full_path(),
    ],
    depends: [cpmd_parser_params_bin, force_input_step_a_bin],
    suite: ['e2e', 'cmocka'],
  )
  test(
    'external-charge-errors',
    executable(
      'test_external_charge_errors',
      'tests/test_external_charge_errors.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep, math_dep],
      include_directories: [inc] + cpmdc_params_includes,
      c_args: common_c_args + (has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []),
    ),
    args: [
      water_params_bin.full_path(),
      water_external_potential_bin.full_path(),
      water_external_potential_add_bin.full_path(),
      water_periodic_params_bin.full_path(),
    ],
    depends: [
      water_params_bin,
      water_external_potential_bin,
      water_external_potential_add_bin,
      water_periodic_params_bin,
    ],
    suite: ['e2e', 'cmocka'],
    timeout: 600,
  )
  if not has_cpmd
    test(
      'linear-response',
      executable(
        'test_linear_response',
        'tests/test_linear_response.c',
        dependencies: [cpmdc_embed_shell_dep, cmocka_dep, math_dep],
        include_directories: [inc] + cpmdc_params_includes,
        c_args: common_c_args + capnp_generated_c_args,
      ),
      args: [water_periodic_params_bin.full_path()],
      depends: [water_periodic_params_bin],
      suite: ['e2e', 'cmocka'],
    )
  endif
  test(
    'atomic-number-range',
    executable(
      'test_atomic_number_range',
      'tests/test_atomic_number_range.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep],
      include_directories: inc,
      c_args: common_c_args + (has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []),
    ),
    args: [water_params_bin.full_path()],
    depends: [water_params_bin],
    suite: ['e2e', 'cmocka'],
  )
  test(
    'scf-report',
    executable(
      'test_scf_report',
      ['tests/test_scf_report.c', 'src/cpmdc_scf_report.c'],
      dependencies: [cmocka_dep],
      include_directories: [inc, include_directories('src')],
      c_args: common_c_args,
    ),
    suite: ['cmocka'],
  )
  test(
    'spin-state',
    executable(
      'test_spin_state',
      ['tests/test_spin_state.c', 'src/cpmdc_spin_state.c'],
      dependencies: [cmocka_dep, math_dep],
      include_directories: [inc, include_directories('src')],
      c_args: common_c_args,
    ),
    suite: ['cmocka'],
  )
  test(
    'snapshot-layout',
    executable(
      'test_snapshot_layout',
      'tests/test_snapshot_layout.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep],
      include_directories: inc,
      c_args: common_c_args,
    ),
    args: [water_params_bin.full_path()],
    depends: [water_params_bin],
    suite: ['abi', 'cmocka'],
  )
  test(
    'charges',
    executable(
      'test_charges',
      'tests/test_charges.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep, math_dep],
      include_directories: inc,
      c_args: common_c_args,
    ),
    args: [water_params_bin.full_path()],
    depends: [water_params_bin],
    suite: ['e2e', 'cmocka'] + (has_cpmd ? ['opencpmd'] : []),
    timeout: 300,
  )
  test(
    'session-lifecycle',
    executable(
      'test_session_lifecycle',
      'tests/test_session_lifecycle.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep],
      include_directories: inc,
      c_args: common_c_args,
    ),
    args: [water_params_bin.full_path()],
    depends: [water_params_bin],
    suite: ['e2e', 'cmocka'],
    timeout: 300,
  )
  test(
    'orbital-slot-limit',
    executable(
      'test_orbital_slot_limit',
      'tests/test_orbital_slot_limit.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep],
      include_directories: inc,
      c_args: common_c_args + (has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []),
    ),
    args: [water_params_bin.full_path(), water_blyp_aspc_params_bin.full_path()],
    depends: [water_params_bin, water_blyp_aspc_params_bin],
    suite: ['e2e', 'cmocka'],
    # Every case converges real SCF steps on an OpenCPMD build.
    timeout: has_cpmd ? 1800 : 300,
  )
  test(
    'orbital-note-stored',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_orbital_note_stored.py',
      meson.current_source_dir(),
    ],
    suite: ['embed', 'inventory'],
  )
  test(
    'session-cached-geometry',
    executable(
      'test_session_cached_geometry',
      'tests/test_session_cached_geometry.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep],
      include_directories: inc,
      c_args: common_c_args,
    ),
    args: [water_params_bin.full_path()],
    depends: [water_params_bin],
    suite: ['e2e', 'cmocka'],
    timeout: has_cpmd ? 300 : 30,
  )
  test(
    'session-reordered-gradient',
    executable(
      'test_session_reordered_gradient',
      'tests/test_session_reordered_gradient.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep],
      include_directories: inc,
      c_args: common_c_args,
    ),
    args: [water_params_bin.full_path()],
    depends: [water_params_bin],
    suite: ['e2e', 'cmocka'],
    timeout: has_cpmd ? 300 : 30,
  )
  test(
    'session-nonfinite-positions',
    executable(
      'test_session_nonfinite_positions',
      'tests/test_session_nonfinite_positions.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep, math_dep],
      include_directories: inc,
      c_args: common_c_args,
    ),
    args: [water_params_bin.full_path()],
    depends: [water_params_bin],
    suite: ['e2e', 'cmocka'],
    timeout: has_cpmd ? 300 : 30,
  )
  test(
    'cold-deck-fd',
    executable(
      'test_cold_deck_fd',
      'tests/test_cold_deck_fd.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep],
      include_directories: inc,
      c_args: common_c_args,
    ),
    args: [water_params_bin.full_path(), meson.current_source_dir()],
    depends: [water_params_bin],
    suite: ['e2e', 'cmocka'],
    timeout: has_cpmd ? 600 : 30,
  )
  test(
    'stress-isolated',
    executable(
      'test_stress_isolated',
      'tests/test_stress_isolated.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep],
      include_directories: [inc] + cpmdc_params_includes,
      c_args: common_c_args,
    ),
    args: [
      water_params_bin.full_path(),
      water_periodic_params_bin.full_path(),
      water_force_bin.full_path(),
    ],
    depends: [water_params_bin, water_periodic_params_bin, water_force_bin],
    suite: ['e2e', 'cmocka'],
    timeout: 300,
  )
  test(
    'session-calculate-au',
    executable(
      'test_session_calculate_au',
      'tests/test_session_calculate_au.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep, math_dep],
      include_directories: [inc] + cpmdc_params_includes,
      c_args: common_c_args,
    ),
    args: [water_params_bin.full_path(), water_periodic_params_bin.full_path()],
    depends: [water_params_bin, water_periodic_params_bin],
    suite: ['abi', 'e2e', 'cmocka'],
    timeout: has_sanitize or has_cpmd ? 1800 : 300,
  )
  test(
    'mdi-qm',
    executable(
      'test_mdi_qm',
      ['tests/test_mdi_qm.c', 'tools/mdi/cpmdc_mdi.c'],
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep, math_dep],
      include_directories: [inc, include_directories('tools/mdi')],
      c_args: common_c_args,
    ),
    args: [water_params_bin.full_path(), water_periodic_params_bin.full_path()],
    depends: [water_params_bin, water_periodic_params_bin],
    suite: ['e2e', 'cmocka'],
    timeout: has_sanitize or has_cpmd ? 600 : 60,
  )

  fd_check_exe = executable(
    'cpmdc-fd-check',
    'tools/cpmdc_fd_check.c',
    dependencies: [cpmdc_embed_shell_dep, math_dep],
    include_directories: [inc] + cpmdc_params_includes,
    c_args: common_c_args,
    install: false,
  )
  # The expected stress mismatch is a property of the reference evaluator.
  if not has_cpmd
    test(
      'fd-check-reference',
      python,
      args: [
        meson.current_source_dir() / 'tests/test_fd_check.py',
        fd_check_exe.full_path(),
        water_params_bin.full_path(),
        water_periodic_params_bin.full_path(),
        water_force_bin.full_path(),
      ],
      depends: [
        fd_check_exe,
        water_params_bin,
        water_periodic_params_bin,
        water_force_bin,
      ],
      suite: ['e2e', 'fd-check'],
      timeout: 120,
    )
  endif

  test(
    'embed-warm-no-nomore-clamp',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_embed_warm_no_nomore_clamp.py',
    ],
    suite: ['embed', 'inventory'],
  )
  test(
    'embed-energy-guard',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_embed_energy_guard.py',
      meson.current_source_dir(),
    ],
    suite: ['embed', 'inventory'],
  )
  test(
    'embed-setup-stop-guard',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_embed_setup_stop_guard.py',
      meson.current_source_dir(),
    ],
    suite: ['embed', 'inventory'],
  )
  test(
    'embed-bomd-force-export',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_embed_bomd_force_export.py',
    ],
    suite: ['embed', 'inventory'],
  )
  test(
    'embed-tipri-every',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_embed_tipri_every.py',
    ],
    suite: ['embed', 'inventory'],
  )

  test(
    'opencpmd-patch-integrity',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_opencpmd_patch_integrity.py',
      meson.current_source_dir(),
    ],
    suite: ['embed', 'inventory'],
  )

  test(
    'atomic-overlap-rank',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_atomic_overlap_rank.py',
    ],
    suite: ['embed', 'inventory'],
  )

  test(
    'opencpmd-rebuild-helper',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_opencpmd_rebuild_helper.py',
      meson.current_source_dir(),
    ],
    suite: ['embed', 'inventory'],
  )

  test(
    'opencpmd-embed-objects',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_opencpmd_embed_objects.py',
      meson.current_source_dir(),
    ],
    suite: ['embed', 'inventory'],
  )

  test(
    'feature-inventory',
    python,
    args: [meson.current_source_dir() / 'tools/check_feature_inventory.py'],
    suite: ['inventory'],
  )
  test(
    'cpmd-option-token-coverage',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_cpmd_option_token_coverage.py',
      meson.current_source_dir(),
    ],
    suite: ['params', 'inventory'],
  )
  test(
    'cpmd-schema-render-coverage',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_cpmd_schema_render_coverage.py',
      meson.current_source_dir(),
    ],
    suite: ['params', 'inventory'],
  )
  test(
    'cpmd-base-keyword-inventory',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_cpmd_base_keyword_inventory.py',
      meson.current_source_dir(),
    ],
    suite: ['inventory'],
  )
  test(
    'cpmd-params-field-inventory',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_cpmd_params_field_inventory.py',
      meson.current_source_dir(),
    ],
    suite: ['inventory'],
  )
  test(
    'cpmd-public-abi-inventory',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_cpmd_public_abi_inventory.py',
      meson.current_source_dir(),
    ],
    suite: ['abi', 'inventory'],
  )
  test(
    'shared-dlopen-symbol-coverage',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_shared_dlopen_symbol_coverage.py',
      meson.current_source_dir(),
    ],
    suite: ['abi', 'inventory'],
  )
  test(
    'cpmd-typed-render-field-coverage',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_cpmd_typed_render_field_coverage.py',
      meson.current_source_dir(),
    ],
    suite: ['params', 'inventory'],
  )
  test(
    'cpmd-long-tail-section-coverage',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_cpmd_long_tail_section_coverage.py',
      meson.current_source_dir(),
    ],
    suite: ['params', 'inventory'],
  )
  test(
    'cpmd-inscan-token-fidelity',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_cpmd_inscan_token_fidelity.py',
      '--cpmdc-root',
      meson.current_source_dir(),
    ],
    suite: ['params', 'inventory', 'embed'],
  )
  test(
    'opencpmd-reader-tokens',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_opencpmd_reader_tokens.py',
    ],
    suite: ['inventory'],
  )

  test(
    'cpmd-escape-hatch-coverage',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_cpmd_escape_hatch_coverage.py',
      meson.current_source_dir(),
    ],
    suite: ['params', 'inventory'],
  )
  test(
    'examples-documented',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_examples_documented.py',
      meson.current_source_dir(),
    ],
    suite: ['docs', 'examples'],
  )
  test(
    'no-host-paths',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_no_host_paths.py',
      meson.current_source_dir(),
    ],
    suite: ['docs'],
  )
  test(
    'public-api-docs',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_public_api_docs.py',
      meson.current_source_dir(),
    ],
    suite: ['docs'],
  )
  test(
    'reference-contract',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_reference_contract.py',
      meson.current_source_dir(),
    ],
    suite: ['docs', 'abi'],
  )
  test(
    'reference-contract-mutations',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_reference_contract_mutations.py',
      meson.current_source_dir(),
    ],
    suite: ['docs', 'abi'],
  )
  test(
    'reference-well',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_reference_well.py',
      meson.current_source_dir(),
    ],
    suite: ['docs', 'examples'],
  )
  test(
    'constant-cutoff-npt-plot',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_constant_cutoff_npt_plot.py',
      meson.current_source_dir(),
    ],
    suite: ['docs', 'examples'],
  )
  asan_skip_args = [
    '-c',
    'import sys; print("skipped: shared ASan runtime not available for preload"); sys.exit(77)',
  ]
  test(
    'reference-audit',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_reference_audit.py',
      meson.current_source_dir(),
      meson.project_build_root(),
    ],
    suite: ['docs', 'abi', 'python'],
  )
  test(
    'reference-audit-mutations',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_reference_audit_mutations.py',
      meson.current_source_dir(),
      meson.project_build_root(),
    ],
    suite: ['docs', 'abi', 'python'],
    timeout: 120,
  )
  test(
    'python-mypy-strict',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_mypy_strict.py',
      meson.current_source_dir(),
    ],
    suite: ['python'],
    timeout: 300,
  )
  test(
    'python-api',
    python,
    args: asan_preload_missing ? asan_skip_args : [
      meson.current_source_dir() / 'tests/test_python_api.py',
      meson.current_source_dir(),
      cpmdc_shared.full_path(),
      water_params_bin.full_path(),
      water_periodic_params_bin.full_path(),
    ],
    env: asan_preload_env,
    depends: asan_preload_missing ? [] : [
      cpmdc_shared,
      water_params_bin,
      water_periodic_params_bin,
    ],
    suite: ['python', 'e2e'],
    timeout: has_cpmd ? 1800 : 120,
  )
  pytest_env = asan_preload_env + {
    'OPENBLAS_NUM_THREADS': '1',
    'OMP_NUM_THREADS': '1',
    'MKL_NUM_THREADS': '1',
    'CPMDC_LIBRARY': cpmdc_shared.full_path(),
    'CPMDC_CSVR_LIBRARY': cpmdc_csvr_shared.full_path(),
    'CPMDC_GLE_LIBRARY': cpmdc_gle_shared.full_path(),
    'CPMDC_LANGEVIN_LIBRARY': cpmdc_langevin_shared.full_path(),
    'CPMDC_TEST_PARAMS': water_params_bin.full_path(),
    'CPMDC_TEST_PERIODIC_PARAMS': water_periodic_params_bin.full_path(),
  }
  pytest_depends = [
    cpmdc_shared,
    cpmdc_csvr_shared,
    cpmdc_gle_shared,
    cpmdc_langevin_shared,
    water_params_bin,
    water_periodic_params_bin,
  ]
  # The C cell classifier on its own, for the Python parity tests.
  cell_rank_probe = executable(
    'cell_rank_probe',
    ['tests/cell_rank_probe.c', 'src/cpmdc_cell_rank.c'],
    include_directories: include_directories('src'),
    dependencies: [math_dep],
    c_args: common_c_args,
  )
  pytest_env += {'CPMDC_CELL_RANK_PROBE': cell_rank_probe.full_path()}
  pytest_depends += cell_rank_probe
  if not is_disabler(cpmdc_ipi_exe)
    pytest_env += {'CPMDC_IPI_C': cpmdc_ipi_exe.full_path()}
    pytest_depends += cpmdc_ipi_exe
    # Stands in for cpmdc_session_last_dipole() under LD_PRELOAD.
    ipi_dipole_shim = shared_module(
      'ipi_dipole_shim',
      'tests/ipi_dipole_shim.c',
      name_prefix: '',
      name_suffix: 'so',
      include_directories: include_directories('include'),
      c_args: common_c_args,
      install: false,
    )
    pytest_env += {'CPMDC_IPI_DIPOLE_SHIM': ipi_dipole_shim.full_path()}
    pytest_depends += ipi_dipole_shim
  endif
  if not is_disabler(cpmdc_lammps_plugin)
    pytest_env += {'CPMDC_LAMMPS_PLUGIN': cpmdc_lammps_plugin.full_path()}
    pytest_depends += cpmdc_lammps_plugin
  endif
  if not is_disabler(cpmdc_gromacs_lib)
    pytest_env += {'CPMDC_GROMACS_LIB': cpmdc_gromacs_lib.full_path()}
    pytest_depends += cpmdc_gromacs_lib
  endif
  ipi_dipole_interpose = shared_library(
    'ipi_dipole_interpose',
    'tests/ipi_dipole_interpose.c',
    dependencies: [math_dep],
    c_args: common_c_args,
  )
  pytest_env += {'CPMDC_IPI_DIPOLE_INTERPOSE': ipi_dipole_interpose.full_path()}
  pytest_depends += ipi_dipole_interpose
  test(
    'ipi-dipole-extra',
    executable(
      'test_ipi_extra',
      ['tests/test_ipi_extra.c', 'tools/ipi_extra.c'],
      include_directories: include_directories('tools'),
      dependencies: [cmocka_dep, math_dep],
      c_args: common_c_args,
    ),
    suite: ['cmocka'],
  )
  test(
    'python-pytest',
    python,
    args: asan_preload_missing ? asan_skip_args : [
      '-m',
      'pytest',
      '-q',
      meson.current_source_dir() / 'tests/python',
    ],
    env: asan_preload_missing ? {} : pytest_env,
    depends: asan_preload_missing ? [] : pytest_depends,
    suite: ['python', 'e2e'],
    timeout: has_cpmd ? 3600 : 300,
  )
  docs_examples_timeout = has_cpmd ? 5400 : 180
  if has_sanitize
    docs_examples_timeout = has_cpmd ? 7200 : 360
  endif
  test(
    'docs-examples',
    python,
    args: asan_preload_missing ? asan_skip_args : [
      meson.current_source_dir() / 'tests/test_docs_examples.py',
      meson.current_source_dir(),
      meson.current_build_dir(),
      cpmdc_shared.full_path(),
      water_params_bin.full_path(),
      fd_check_exe.full_path(),
      restart_test_exe.full_path(),
    ],
    env: asan_preload_env,
    depends: asan_preload_missing ? [] : [
      cpmdc_shared,
      water_params_bin,
      water_force_bin,
      fd_check_exe,
      restart_test_exe,
      cpmdc_restart_exe,
      example_host_step,
    ],
    suite: ['docs', 'examples'],
    timeout: docs_examples_timeout,
  )
  test(
    'tutorials-run',
    python,
    args: asan_preload_missing ? asan_skip_args : [
      meson.current_source_dir() / 'tests/test_tutorials_run.py',
      meson.current_source_dir(),
      meson.current_build_dir(),
      cpmdc_shared.full_path(),
      water_params_bin.full_path(),
    ],
    env: asan_preload_env,
    depends: asan_preload_missing ? [] : [cpmdc_shared, water_params_bin],
    suite: ['docs', 'examples', 'e2e'],
    timeout: has_cpmd ? 900 : 180,
  )
  test(
    'c-abi-baseline',
    find_program('sh'),
    args: [
      meson.current_source_dir() / 'scripts/abi_check.sh',
      cpmdc_shared.full_path(),
      meson.current_source_dir() / 'scripts/abi_baseline.txt',
    ],
    depends: [cpmdc_shared],
    suite: ['abi'],
  )
  test(
    'c-abi-inventory',
    python,
    args: [
      meson.current_source_dir() / 'scripts/abi_inventory.py',
      '--check',
      cpmdc_shared.full_path(),
    ],
    depends: [cpmdc_shared],
    suite: ['abi', 'inventory'],
  )
  test(
    'inventory-docs',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_inventory_docs.py',
      meson.current_source_dir(),
    ],
    suite: ['docs', 'inventory'],
  )
  test(
    'cpmd-embedding-docs-coverage',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_cpmd_embedding_docs_coverage.py',
      meson.current_source_dir(),
    ],
    suite: ['docs', 'abi', 'params'],
  )
  test(
    'lychee-toml-excludes',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_lychee_toml.py',
      meson.current_source_dir(),
    ],
    suite: ['docs'],
  )
  test(
    'cpmd-public-header-docs-coverage',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_cpmd_public_header_docs_coverage.py',
      meson.current_source_dir(),
    ],
    suite: ['docs', 'abi', 'params'],
  )
  test(
    'readme-navigation',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_readme_navigation.py',
      meson.current_source_dir(),
    ],
    suite: ['docs'],
  )
  test(
    'check-snapper',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_check_snapper.py',
      meson.current_source_dir(),
    ],
    suite: ['docs'],
  )
  test(
    'overlay-merge-docs',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_overlay_merge_docs.py',
      meson.current_source_dir(),
    ],
    suite: ['docs'],
  )
  test(
    'docs-coverage-inventory',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_docs_coverage_inventory.py',
      meson.current_source_dir(),
    ],
    suite: ['docs', 'inventory'],
  )
  test(
    'docs-site-chrome',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_docs_site_chrome.py',
      meson.current_source_dir(),
    ],
    suite: ['docs'],
  )
  test(
    'isa-portable',
    python,
    args: [
      meson.current_source_dir() / 'tests/test_isa_portable.py',
      meson.current_source_dir(),
    ],
    suite: ['docs'],
  )
  test(
    'params-escape-render',
    executable(
      'test_params_escape_render',
      'tests/test_params_escape_render.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep],
    ),
    args: [params_escape_bin.full_path()],
    depends: [params_escape_bin],
    suite: ['params'],
  )
  test(
    'raw-periodic-block',
    executable(
      'test_raw_periodic_block',
      ['tests/test_raw_periodic_block.c', 'src/cpmdc_features.c'],
      dependencies: [cmocka_dep] + cpmdc_params_deps,
      include_directories: [inc] + cpmdc_params_includes,
      sources: cpmdc_params_sources,
      c_args: common_c_args,
    ),
    args: [params_raw_periodic_bin.full_path()],
    depends: [params_raw_periodic_bin],
    suite: ['params'],
  )
  params_scalar_blyp_bin = custom_target(
    'params_scalar_blyp_bin',
    input: 'tests/params_scalar_blyp.capnp.txt',
    output: 'params_scalar_blyp.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  test(
    'periodic-cell-deck',
    executable(
      'test_periodic_cell_deck',
      'tests/test_periodic_cell_deck.c',
      dependencies: [cpmdc_embed_shell_dep, math_dep],
      include_directories: [inc] + cpmdc_params_includes,
      c_args: common_c_args + capnp_generated_c_args + (
        has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []
      ),
    ),
    args: [params_scalar_blyp_bin.full_path()],
    depends: [params_scalar_blyp_bin],
    suite: ['params'],
  )
  pp_dir_test_args = []
  pp_dir_test_deps = []
  if has_cpmd
    pp_dir_test_args = [
      water_params_bin.full_path(),
      meson.current_source_dir() / 'tests/encode_capnp.py',
      capnp.full_path(),
      meson.current_source_dir() / 'schema/Potentials.capnp',
      meson.current_source_dir() / 'tests/water_blyp_params.capnp.txt',
    ]
    pp_dir_test_deps = [water_params_bin]
  endif
  test(
    'pp-dir-and-species',
    executable(
      'test_pp_dir_and_species',
      'tests/test_pp_dir_and_species.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep, math_dep],
      include_directories: [inc],
      c_args: common_c_args + (has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []),
    ),
    args: pp_dir_test_args,
    depends: pp_dir_test_deps,
    suite: ['e2e', 'cmocka'],
    timeout: 900,
  )

  # Golden values from cpmd.x, which keeps the deck's coordinates in the
  # isolated cell: compare without the recentring, with atoms outside it.
  cpmd_x_parity_env = {'CPMDC_RECENTER': 'off', 'CPMDC_RECENTER_MARGIN': '-1'}
  if has_cpmd
    test(
      'water-capnp-cli-parity',
      executable(
        'test_water_capnp_cli_parity',
        'tests/test_water_capnp_cli_parity.c',
        dependencies: [cpmdc_embed_shell_dep, math_dep],
      ),
      args: [water_params_bin.full_path(), water_force_bin.full_path()],
      depends: [water_params_bin, water_force_bin],
      env: cpmd_x_parity_env,
      suite: ['e2e', 'water'],
      timeout: 600,
    )

    si3n4_box_params_bin = custom_target(
      'si3n4_box_params_bin',
      input: 'tests/si3n4_box_params.capnp.txt',
      output: 'si3n4_box_params.bin',
      command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
    )
    si3n4_box145_bin = custom_target(
      'si3n4_box145_bin',
      input: 'tests/force_input_si3n4_box145.capnp.txt',
      output: 'force_input_si3n4_box145.bin',
      command: encode + ['ForceInput', '@INPUT@', '@OUTPUT@'],
    )
    test(
      'box-cell-energy',
      executable(
        'test_box_cell_energy',
        'tests/test_box_cell_energy.c',
        dependencies: [cpmdc_embed_shell_dep, math_dep],
      ),
      args: [si3n4_box_params_bin.full_path(), si3n4_box145_bin.full_path()],
      depends: [si3n4_box_params_bin, si3n4_box145_bin],
      suite: ['e2e'],
      timeout: 900,
    )

    silylamine_params_bin = custom_target(
      'silylamine_params_bin',
      input: 'tests/silylamine_blyp_params.capnp.txt',
      output: 'silylamine_blyp_params.bin',
      command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
    )
    water_pbe0_hockney_params_bin = custom_target(
      'water_pbe0_hockney_params_bin',
      input: 'tests/water_pbe0_hockney_params.capnp.txt',
      output: 'water_pbe0_hockney_params.bin',
      command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
    )
    water_dipole_40ry_params_bin = custom_target(
      'water_dipole_40ry_params_bin',
      input: 'tests/water_blyp_dipole_40ry_params.capnp.txt',
      output: 'water_blyp_dipole_40ry_params.bin',
      command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
    )
    water_dipole_50ry_params_bin = custom_target(
      'water_dipole_50ry_params_bin',
      input: 'tests/water_blyp_dipole_50ry_params.capnp.txt',
      output: 'water_blyp_dipole_50ry_params.bin',
      command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
    )
    test(
      'embed-teardown',
      executable(
        'test_embed_teardown',
        'tests/test_embed_teardown.c',
        dependencies: [cpmdc_embed_shell_dep, cmocka_dep, math_dep],
        include_directories: [inc],
        c_args: common_c_args,
      ),
      args: [
        water_params_bin.full_path(),
        silylamine_params_bin.full_path(),
        water_pbe0_hockney_params_bin.full_path(),
        water_dipole_40ry_params_bin.full_path(),
        water_dipole_50ry_params_bin.full_path(),
      ],
      depends: [
        water_params_bin,
        silylamine_params_bin,
        water_pbe0_hockney_params_bin,
        water_dipole_40ry_params_bin,
        water_dipole_50ry_params_bin,
      ],
      suite: ['e2e', 'cmocka'],
      timeout: 900,
    )

    water_maxiter2_params_bin = custom_target(
      'water_maxiter2_params_bin',
      input: 'tests/water_blyp_maxiter2_params.capnp.txt',
      output: 'water_blyp_maxiter2_params.bin',
      command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
    )
    water_pcg_maxiter2_params_bin = custom_target(
      'water_pcg_maxiter2_params_bin',
      input: 'tests/water_blyp_pcg_maxiter2_params.capnp.txt',
      output: 'water_blyp_pcg_maxiter2_params.bin',
      command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
    )
    test(
      'scf-unconverged',
      executable(
        'test_scf_unconverged',
        'tests/test_scf_unconverged.c',
        dependencies: [cpmdc_embed_shell_dep, cmocka_dep, math_dep],
        include_directories: [inc],
        c_args: common_c_args,
      ),
      args: [
        water_maxiter2_params_bin.full_path(),
        water_pcg_maxiter2_params_bin.full_path(),
      ],
      depends: [water_maxiter2_params_bin, water_pcg_maxiter2_params_bin],
      suite: ['e2e', 'cmocka'],
      timeout: 600,
    )

    water_odiis_pcg_params_bin = custom_target(
      'water_odiis_pcg_params_bin',
      input: 'tests/water_blyp_odiis_pcg_params.capnp.txt',
      output: 'water_blyp_odiis_pcg_params.bin',
      command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
    )
    test(
      'first-pass-optimiser',
      executable(
        'test_first_pass_optimiser',
        'tests/test_first_pass_optimiser.c',
        dependencies: [cpmdc_embed_shell_dep, cmocka_dep, math_dep],
        include_directories: [inc],
        c_args: common_c_args,
      ),
      args: [
        water_params_bin.full_path(),
        water_odiis_pcg_params_bin.full_path(),
      ],
      depends: [water_params_bin, water_odiis_pcg_params_bin],
      suite: ['e2e', 'cmocka'],
      timeout: 900,
    )

    h2_kpoints_bins = []
    foreach variant : [
      ['small', '4.0', '60'],
      ['wide', '4.4', '60'],
      ['short', '4.0', '8'],
    ]
      h2_kpoints_bins += custom_target(
        'h2_kpoints_' + variant[0] + '_params_bin',
        input: configure_file(
          input: 'tests/h2_kpoints_params.capnp.txt.in',
          output: 'h2_kpoints_' + variant[0] + '_params.capnp.txt',
          configuration: {'CELL': variant[1], 'MAXITER': variant[2]},
        ),
        output: 'h2_kpoints_' + variant[0] + '_params.bin',
        command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
      )
    endforeach
    test(
      'kpoint-setups',
      executable(
        'test_kpoint_setups',
        'tests/test_kpoint_setups.c',
        dependencies: [cpmdc_embed_shell_dep, cmocka_dep, math_dep],
        include_directories: [inc],
        c_args: common_c_args,
      ),
      args: h2_kpoints_bins,
      suite: ['e2e', 'cmocka'],
      timeout: 600,
    )
  endif

  # The reference build skips it at run time (cpmdc_available() is 0).
  water_aspc_params_bin = custom_target(
    'water_aspc_params_bin',
    input: 'tests/water_aspc_params.capnp.txt',
    output: 'water_aspc_params.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  test(
    'extrapolate-wfn',
    executable(
      'test_extrapolate_wfn',
      'tests/test_extrapolate_wfn.c',
      dependencies: [cpmdc_embed_shell_dep, math_dep],
      c_args: common_c_args,
    ),
    args: [
      water_aspc_params_bin.full_path(),
      meson.current_source_dir() / 'tests/golden/water_aspc_bomd.txt',
      meson.current_source_dir() / 'tests/golden/water_aspc_two_key.txt',
    ],
    depends: [water_aspc_params_bin],
    env: cpmd_x_parity_env,
    suite: ['e2e'],
    timeout: 1800,
  )

  water_xlbomd_params_bin = custom_target(
    'water_xlbomd_params_bin',
    input: 'tests/xlbomd/water_xlbomd_params.capnp.txt',
    output: 'water_xlbomd_params.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  water_xlbomd_bad_params_bin = custom_target(
    'water_xlbomd_bad_params_bin',
    input: 'tests/xlbomd/water_xlbomd_bad_params.capnp.txt',
    output: 'water_xlbomd_bad_params.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  test(
    'xlbomd',
    executable(
      'test_xlbomd',
      'tests/test_xlbomd.c',
      dependencies: [
        cpmdc_embed_shell_dep,
        cpmdc_restart_dep,
        cmocka_dep,
        math_dep,
      ],
      include_directories: [inc],
      c_args: common_c_args,
    ),
    args: [
      water_aspc_params_bin.full_path(),
      water_xlbomd_params_bin.full_path(),
      water_xlbomd_bad_params_bin.full_path(),
      meson.current_source_dir() / 'tests/golden/water_xlbomd_bomd.txt',
    ],
    depends: [
      water_aspc_params_bin,
      water_xlbomd_params_bin,
      water_xlbomd_bad_params_bin,
    ],
    suite: ['cmocka', 'e2e'],
    timeout: has_cpmd ? 600 : 120,
  )

  test(
    'features-cmocka',
    executable(
      'test_features_cmocka',
      ['tests/test_features_cmocka.c', 'src/cpmdc_features.c'],
      dependencies: [cmocka_dep],
      include_directories: inc,
      c_args: common_c_args,
    ),
    suite: ['inventory', 'cmocka'],
  )
  water_params_70_txt = custom_target(
    'water_params_70_txt',
    output: 'water_blyp_params_70.capnp.txt',
    command: [
      python,
      '-c',
      'import pathlib,sys; t=pathlib.Path(sys.argv[1]).read_text().replace("50.0","70.0"); pathlib.Path(sys.argv[2]).write_text(t)',
      meson.current_source_dir() / 'tests/water_blyp_params.capnp.txt',
      '@OUTPUT@',
    ],
  )
  water_params_70_bin = custom_target(
    'water_params_70_bin',
    input: water_params_70_txt,
    output: 'water_blyp_params_70.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  test(
    'capnp-drives-config',
    executable(
      'test_capnp_drives_config',
      'tests/test_capnp_drives_config.c',
      dependencies: [cmocka_dep] + cpmdc_params_deps,
      include_directories: [inc] + cpmdc_params_includes,
      sources: cpmdc_params_sources,
      c_args: common_c_args,
    ),
    args: [water_params_bin.full_path(), water_params_70_bin.full_path()],
    depends: [water_params_bin, water_params_70_bin],
    suite: ['params', 'capnp'],
  )


  params_cp_md_bin = custom_target(
    'params_cp_md_bin',
    input: 'tests/params_cp_md.capnp.txt',
    output: 'params_cp_md.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_dft_func_bin = custom_target(
    'params_dft_func_bin',
    input: 'tests/params_dft_functionals.capnp.txt',
    output: 'params_dft_functionals.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_cpmd_geometry_bin = custom_target(
    'params_cpmd_geometry_bin',
    input: 'tests/params_cpmd_geometry.capnp.txt',
    output: 'params_cpmd_geometry.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_dft_scalars_bin = custom_target(
    'params_dft_scalars_bin',
    input: 'tests/params_dft_scalars.capnp.txt',
    output: 'params_dft_scalars.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_cpmd_dynamics_bin = custom_target(
    'params_cpmd_dynamics_bin',
    input: 'tests/params_cpmd_dynamics.capnp.txt',
    output: 'params_cpmd_dynamics.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_cpmd_misc_bin = custom_target(
    'params_cpmd_misc_bin',
    input: 'tests/params_cpmd_misc.capnp.txt',
    output: 'params_cpmd_misc.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_long_tail_sections_bin = custom_target(
    'params_long_tail_sections_bin',
    input: 'tests/params_long_tail_sections.capnp.txt',
    output: 'params_long_tail_sections.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_vdw_controls_bin = custom_target(
    'params_vdw_controls_bin',
    input: 'tests/params_vdw_controls.capnp.txt',
    output: 'params_vdw_controls.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_system_controls_bin = custom_target(
    'params_system_controls_bin',
    input: 'tests/params_system_controls.capnp.txt',
    output: 'params_system_controls.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  test(
    'constant-cutoff-deck',
    executable(
      'test_constant_cutoff_deck',
      'tests/test_constant_cutoff_deck.c',
      dependencies: [cpmdc_embed_shell_dep, math_dep],
      include_directories: [inc] + cpmdc_params_includes,
      c_args: common_c_args + capnp_generated_c_args,
    ),
    args: [
      water_periodic_params_bin.full_path(),
      params_scalar_blyp_bin.full_path(),
      params_raw_periodic_bin.full_path(),
      params_system_controls_bin.full_path(),
    ],
    depends: [
      water_periodic_params_bin,
      params_scalar_blyp_bin,
      params_raw_periodic_bin,
      params_system_controls_bin,
    ],
    suite: ['params'],
  )
  params_system_kpoints_monkhorst_bin = custom_target(
    'params_system_kpoints_monkhorst_bin',
    input: 'tests/params_system_kpoints_monkhorst.capnp.txt',
    output: 'params_system_kpoints_monkhorst.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_system_kpoints_bands_bin = custom_target(
    'params_system_kpoints_bands_bin',
    input: 'tests/params_system_kpoints_bands.capnp.txt',
    output: 'params_system_kpoints_bands.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_system_cdft_acceptor_wmult_bin = custom_target(
    'params_system_cdft_acceptor_wmult_bin',
    input: 'tests/params_system_cdft_acceptor_wmult.capnp.txt',
    output: 'params_system_cdft_acceptor_wmult.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_system_couplings_prod_bin = custom_target(
    'params_system_couplings_prod_bin',
    input: 'tests/params_system_couplings_prod.capnp.txt',
    output: 'params_system_couplings_prod.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_system_couplings_linres_bin = custom_target(
    'params_system_couplings_linres_bin',
    input: 'tests/params_system_couplings_linres.capnp.txt',
    output: 'params_system_couplings_linres.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_system_couplings_lists_bin = custom_target(
    'params_system_couplings_lists_bin',
    input: 'tests/params_system_couplings_lists.capnp.txt',
    output: 'params_system_couplings_lists.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_system_cell_qualifiers_bin = custom_target(
    'params_system_cell_qualifiers_bin',
    input: 'tests/params_system_cell_qualifiers.capnp.txt',
    output: 'params_system_cell_qualifiers.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_system_cell_vectors_bin = custom_target(
    'params_system_cell_vectors_bin',
    input: 'tests/params_system_cell_vectors.capnp.txt',
    output: 'params_system_cell_vectors.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  test(
    'cell-vector-boundary',
    executable(
      'test_cell_vector_boundary',
      'tests/test_cell_vector_boundary.c',
      dependencies: [cpmdc_embed_shell_dep, math_dep],
      include_directories: [inc] + cpmdc_params_includes,
      c_args: common_c_args,
    ),
    args: [params_system_cell_vectors_bin.full_path()],
    depends: [params_system_cell_vectors_bin],
    suite: ['params'],
  )
  params_system_bad_occupation_bin = custom_target(
    'params_system_bad_occupation_bin',
    input: 'tests/params_system_bad_occupation.capnp.txt',
    output: 'params_system_bad_occupation.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_system_multiplicity_section_bin = custom_target(
    'params_system_multiplicity_section_bin',
    input: 'tests/params_system_multiplicity_section.capnp.txt',
    output: 'params_system_multiplicity_section.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_system_multiplicity_top_bin = custom_target(
    'params_system_multiplicity_top_bin',
    input: 'tests/params_system_multiplicity_top.capnp.txt',
    output: 'params_system_multiplicity_top.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_system_has_charge_zero_bin = custom_target(
    'params_system_has_charge_zero_bin',
    input: 'tests/params_system_has_charge_zero.capnp.txt',
    output: 'params_system_has_charge_zero.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_atoms_extras_bin = custom_target(
    'params_atoms_extras_bin',
    input: 'tests/params_atoms_extras.capnp.txt',
    output: 'params_atoms_extras.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_atoms_extras_rebuild_bin = custom_target(
    'params_atoms_extras_rebuild_bin',
    input: 'tests/params_atoms_extras_rebuild.capnp.txt',
    output: 'params_atoms_extras_rebuild.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_atoms_extras_bad_index_bin = custom_target(
    'params_atoms_extras_bad_index_bin',
    input: 'tests/params_atoms_extras_bad_index.capnp.txt',
    output: 'params_atoms_extras_bad_index.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )

  params_method_only_bin = custom_target(
    'params_method_only_bin',
    input: 'tests/params_method_only.capnp.txt',
    output: 'params_method_only.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )
  params_atoms_from_message_bin = custom_target(
    'params_atoms_from_message_bin',
    input: 'tests/params_atoms_from_message.capnp.txt',
    output: 'params_atoms_from_message.bin',
    command: encode + ['CPMDParams', '@INPUT@', '@OUTPUT@'],
  )

  test(
    'capnp-fortran-apply',
    executable(
      'test_capnp_fortran_apply',
      'tests/test_capnp_fortran_apply.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep, math_dep],
      include_directories: [inc] + cpmdc_params_includes,
      c_args: common_c_args + capnp_generated_c_args + (
        has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []
      ),
    ),
    args: [
      effective_top_params_bin.full_path(),
      effective_section_params_bin.full_path(),
      cpmd_parser_params_bin.full_path(),
      params_atoms_extras_bin.full_path(),
      params_method_only_bin.full_path(),
      params_atoms_from_message_bin.full_path(),
    ],
    depends: [
      effective_top_params_bin,
      effective_section_params_bin,
      cpmd_parser_params_bin,
      params_atoms_extras_bin,
      params_method_only_bin,
      params_atoms_from_message_bin,
    ],
    suite: ['cmocka', 'params', 'capnp-fortran'],
  )

  test(
    'atoms-extras-rebuild',
    executable(
      'test_atoms_extras_rebuild',
      'tests/test_atoms_extras_rebuild.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep],
      include_directories: [inc] + cpmdc_params_includes,
      c_args: common_c_args + capnp_generated_c_args + (
        has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []
      ),
    ),
    args: [
      params_atoms_extras_rebuild_bin.full_path(),
      params_atoms_extras_bad_index_bin.full_path(),
    ],
    depends: [
      params_atoms_extras_rebuild_bin,
      params_atoms_extras_bad_index_bin,
    ],
    suite: ['cmocka', 'params'],
  )

  test(
    'long-method-deck',
    executable(
      'test_long_method_deck',
      'tests/test_long_method_deck.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep],
      include_directories: [inc] + cpmdc_params_includes,
      c_args: common_c_args + capnp_generated_c_args + (
        has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []
      ),
    ),
    suite: ['cmocka', 'params'],
  )

  test(
    'cold-deck-cell',
    executable(
      'test_cold_deck_cell',
      'tests/test_cold_deck_cell.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep],
      include_directories: [inc, include_directories('src')],
      c_args: common_c_args + (has_cpmd ? ['-DCPMDC_HAS_CPMD=1'] : []),
    ),
    suite: ['cmocka', 'params'],
  )

  # The overlay deck has no ANGSTROM, and its box is 10 Bohr: the cell the
  # deck evaluated before the box was the cell.
  force_input_overlay_step_bin = custom_target(
    'force_input_overlay_step_bin',
    input: 'tests/force_input_overlay_step.capnp.txt',
    output: 'force_input_overlay_step.bin',
    command: encode + ['ForceInput', '@INPUT@', '@OUTPUT@'],
  )
  potential_config_common_cpmd_bin = custom_target(
    'potential_config_common_cpmd_bin',
    input: 'tests/potential_config_common_cpmd.capnp.txt',
    output: 'potential_config_common_cpmd.bin',
    command: encode + ['PotentialConfig', '@INPUT@', '@OUTPUT@'],
  )
  potential_config_overlay_arm_bin = custom_target(
    'potential_config_overlay_arm_bin',
    input: 'tests/potential_config_overlay_arm.capnp.txt',
    output: 'potential_config_overlay_arm.bin',
    command: encode + ['PotentialConfig', '@INPUT@', '@OUTPUT@'],
  )
  potential_config_common_cpmd_reject_bin = custom_target(
    'potential_config_common_cpmd_reject_bin',
    input: 'tests/potential_config_common_cpmd_reject.capnp.txt',
    output: 'potential_config_common_cpmd_reject.bin',
    command: encode + ['PotentialConfig', '@INPUT@', '@OUTPUT@'],
  )
  test(
    'params-cp-dft-render',
    executable(
      'test_params_cp_dft_render',
      ['tests/test_params_cp_dft_render.c', 'src/cpmdc_features.c'],
      dependencies: [cmocka_dep] + cpmdc_params_deps,
      include_directories: [inc] + cpmdc_params_includes,
      sources: cpmdc_params_sources,
      c_args: common_c_args,
    ),
    args: [meson.current_build_dir()],
    depends: [
      params_cp_md_bin,
      params_dft_func_bin,
      params_cpmd_geometry_bin,
      params_dft_scalars_bin,
      params_cpmd_dynamics_bin,
      params_cpmd_misc_bin,
      params_long_tail_sections_bin,
      params_vdw_controls_bin,
      params_system_controls_bin,
      params_system_kpoints_monkhorst_bin,
      params_system_kpoints_bands_bin,
      params_system_cdft_acceptor_wmult_bin,
      params_system_couplings_prod_bin,
      params_system_couplings_linres_bin,
      params_system_couplings_lists_bin,
      params_system_cell_qualifiers_bin,
      params_system_cell_vectors_bin,
      params_system_bad_occupation_bin,
      params_atoms_extras_bin,
      params_system_multiplicity_section_bin,
      params_system_multiplicity_top_bin,
      params_system_has_charge_zero_bin,
    ],
    suite: ['params', 'inventory'],
  )

  test(
    'configure-overlay',
    executable(
      'test_configure_overlay',
      'tests/test_configure_overlay.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep],
      include_directories: [inc] + cpmdc_params_includes,
      c_args: common_c_args + capnp_generated_c_args,
    ),
    args: [
      potential_config_common_cpmd_bin,
      potential_config_common_cpmd_reject_bin,
      force_input_overlay_step_bin,
      params_system_bad_occupation_bin,
      potential_config_overlay_arm_bin,
    ],
    suite: ['params', 'capnp'],
    timeout: has_cpmd or has_sanitize ? 300 : 30,
  )
  params_render_reject_exe = executable(
    'test_params_render_reject',
    'tests/test_params_render_reject.c',
    dependencies: [cpmdc_embed_shell_dep],
    include_directories: [inc] + cpmdc_params_includes,
    c_args: common_c_args + capnp_generated_c_args,
  )
  test(
    'params-bad-occupation-should-fail',
    params_render_reject_exe,
    args: ['--params', params_system_bad_occupation_bin],
    depends: [params_system_bad_occupation_bin],
    should_fail: true,
    suite: ['params', 'negative'],
    timeout: has_cpmd or has_sanitize ? 120 : 30,
  )
  test(
    'params-atoms-extras-bad-index-should-fail',
    params_render_reject_exe,
    args: ['--atoms-extras', params_atoms_extras_bad_index_bin],
    depends: [params_atoms_extras_bad_index_bin],
    should_fail: true,
    suite: ['params', 'negative'],
    timeout: has_cpmd or has_sanitize ? 120 : 30,
  )
  test(
    'config-overlay-reject-should-fail',
    params_render_reject_exe,
    args: ['--config', potential_config_common_cpmd_reject_bin],
    depends: [potential_config_common_cpmd_reject_bin],
    should_fail: true,
    suite: ['params', 'negative'],
    timeout: has_cpmd or has_sanitize ? 120 : 30,
  )
  test(
    'oneshot-nonfinite',
    executable(
      'test_oneshot_nonfinite',
      'tests/test_oneshot_nonfinite.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep, math_dep],
      include_directories: [inc] + cpmdc_params_includes,
      c_args: common_c_args + capnp_generated_c_args,
    ),
    args: [
      water_params_bin.full_path(),
      potential_config_common_cpmd_bin.full_path(),
    ],
    depends: [water_params_bin, potential_config_common_cpmd_bin],
    suite: ['e2e', 'cmocka'],
    timeout: has_cpmd ? 300 : 30,
  )
  test(
    'oneshot-refusal-keeps-state',
    executable(
      'test_oneshot_refusal_keeps_state',
      'tests/test_oneshot_refusal_keeps_state.c',
      dependencies: [cpmdc_embed_shell_dep, cmocka_dep, math_dep],
      include_directories: inc,
      c_args: common_c_args,
    ),
    args: [water_params_bin.full_path()],
    depends: [water_params_bin],
    suite: ['e2e', 'cmocka'],
    timeout: has_cpmd ? 300 : 30,
  )

  meson_prog = find_program('meson', required: false)
  pkg_config_prog = find_program('pkgconf', 'pkg-config', required: false)
  if meson_prog.found()
    test(
      'cpmdc-installed-runpath',
      python,
      args: [
        meson.current_source_dir() / 'tests/test_installed_runpath.py',
        '--source-dir',
        meson.current_source_dir(),
        '--build-root',
        meson.current_build_dir() / 'installed-runpath',
        '--meson',
        meson_prog.full_path(),
        '--cc',
        cc.cmd_array().length() > 1 ? cc.cmd_array()[1] : cc.cmd_array()[0],
        '--fc',
        fc.cmd_array().length() > 1 ? fc.cmd_array()[1] : fc.cmd_array()[0],
      ],
      is_parallel: false,
      timeout: 1200,
      suite: 'packaging',
    )
  endif
  if meson_prog.found()
    test(
      'cpmdc-installed-pkgconfig-layouts',
      python,
      args: [
        meson.current_source_dir() / 'tests/test_installed_pkgconfig_layouts.py',
        '--source-dir',
        meson.current_source_dir(),
        '--build-root',
        meson.current_build_dir() / 'installed-pkgconfig-layouts',
        '--meson',
        meson_prog.full_path(),
        '--cc',
        cc.cmd_array().length() > 1 ? cc.cmd_array()[1] : cc.cmd_array()[0],
        '--fc',
        fc.cmd_array().length() > 1 ? fc.cmd_array()[1] : fc.cmd_array()[0],
      ],
      is_parallel: false,
      timeout: 1200,
      suite: 'packaging',
    )
  endif
  if meson_prog.found() and pkg_config_prog.found()
    test(
      'cpmdc-installed-package-consumer',
      python,
      args: [
        meson.current_source_dir() / 'tests/test_installed_pkgconfig_consumer.py',
        '--source-dir',
        meson.current_source_dir(),
        '--build-root',
        meson.current_build_dir() / 'installed-package-consumer',
        '--install-prefix',
        meson.current_build_dir() / 'installed-package-prefix',
        '--meson',
        meson_prog.full_path(),
        '--cc',
        cc.cmd_array().length() > 1 ? cc.cmd_array()[1] : cc.cmd_array()[0],
        '--fc',
        fc.cmd_array().length() > 1 ? fc.cmd_array()[1] : fc.cmd_array()[0],
        '--pkg-config',
        pkg_config_prog.full_path(),
      ],
      is_parallel: false,
      timeout: 1200,
      suite: 'packaging',
    )
  endif

endif

# Structure-factor scaffold. Separate from the embed library and the reference potential.
if get_option('with_pwscale')
  pwscale_omp = dependency('openmp', language: 'c', required: true)
  pwscale_c_args = ['-D_POSIX_C_SOURCE=200809L']
  pwscale_deps = [math_dep, rgsafemath_dep, pwscale_omp]
  pwscale_sources = ['src/cpmdc_pwscale.c']
  if mpi_c_dep.found()
    pwscale_c_args += ['-DCPMDC_PWSCALE_HAVE_MPI=1']
    pwscale_deps += [mpi_c_dep]
  endif
  pwscale_objects = []
  if get_option('with_pwscale_cuda')
    nvcc = find_program('nvcc', required: true)
    # sm_70 is the floor for the double-precision atomicAdd in the scaffold kernel.
    pwscale_cuda = custom_target(
      'cpmdc_pwscale_cuda',
      input: 'src/cpmdc_pwscale_cuda.cu',
      output: 'cpmdc_pwscale_cuda.o',
      command: [
        nvcc,
        '-O2',
        '-arch=sm_70',
        '-I' + meson.current_source_dir() / 'include',
        '-c',
        '@INPUT@',
        '-o',
        '@OUTPUT@',
      ],
    )
    pwscale_objects += [pwscale_cuda]
  else
    pwscale_sources += ['src/cpmdc_pwscale_cuda_stub.c']
  endif
  pwscale_lib = static_library(
    'cpmdc_pwscale',
    pwscale_sources,
    objects: pwscale_objects,
    include_directories: inc,
    c_args: common_c_args + pwscale_c_args,
    dependencies: pwscale_deps,
  )
  pwscale_dep = declare_dependency(
    link_with: pwscale_lib,
    include_directories: [inc, include_directories('bench')],
    dependencies: pwscale_deps,
  )
  pwscale_fft_args = []
  pwscale_fft_deps = []
  fftw3 = cc.find_library('fftw3', required: false)
  fftw3_omp = cc.find_library('fftw3_omp', required: false)
  if fftw3.found() and fftw3_omp.found() and cc.has_header('fftw3.h')
    pwscale_fft_args += ['-DCPMDC_PWSCALE_HAVE_FFTW=1']
    pwscale_fft_deps += [fftw3, fftw3_omp]
  endif
  pwscale_harness = executable(
    'cpmdc-pwscale',
    ['bench/pwscale_harness.c', 'bench/pwscale_fft.c'],
    c_args: common_c_args + pwscale_c_args + pwscale_fft_args,
    include_directories: [inc, include_directories('bench')],
    dependencies: [pwscale_dep] + pwscale_fft_deps,
    install: false,
  )
  if get_option('with_tests')
    mpirun = find_program('mpirun', required: false)
    pwscale_launcher_count = mpirun.found() and mpi_c_dep.found() ? '1' : '--direct'
    pwscale_test_runner = [run_mpi_test, pwscale_launcher_count]
    pwscale_agree = executable(
      'test_pwscale_agreement',
      'tests/test_pwscale_agreement.c',
      c_args: common_c_args + pwscale_c_args,
      include_directories: inc,
      dependencies: pwscale_dep,
    )
    test(
      'pwscale-agreement',
      python,
      args: pwscale_test_runner + [pwscale_agree],
      suite: ['pwscale'],
      timeout: 120,
    )
    test(
      'pwscale-oracle',
      python,
      args: [meson.current_source_dir() / 'tests/pwscale_oracle.py'],
      suite: ['pwscale'],
    )
    test(
      'pwscale-logger',
      python,
      args: pwscale_test_runner + [
        python,
        meson.current_source_dir() / 'tests/test_pwscale_logger.py',
        pwscale_harness,
      ],
      suite: ['pwscale'],
      timeout: 120,
    )
    test(
      'pwscale-cuda-include',
      python,
      args: [
        meson.current_source_dir() / 'tests/test_pwscale_cuda_include.py',
        meson.current_source_dir(),
      ],
      suite: ['pwscale'],
    )
    if fftw3.found() and fftw3_omp.found() and cc.has_header('fftw3.h')
      pwscale_fft_fail = executable(
        'test_pwscale_fft_fail',
        ['tests/test_pwscale_fft_fail.c', 'bench/pwscale_fft.c'],
        c_args: common_c_args + pwscale_c_args + pwscale_fft_args,
        include_directories: [inc, include_directories('bench')],
        dependencies: [pwscale_dep] + pwscale_fft_deps,
      )
      test(
        'pwscale-fft-fail',
        python,
        args: pwscale_test_runner + [pwscale_fft_fail],
        suite: ['pwscale'],
        timeout: 60,
      )
    else
      message(
        'pwscale-fft-fail: skipped (need libfftw3, libfftw3_omp, and fftw3.h)',
      )
    endif
    if mpirun.found() and mpi_c_dep.found()
      foreach np : ['2', '4', '8']
        test(
          'pwscale-agreement-mpi-' + np,
          python,
          args: [run_mpi_test, np, pwscale_agree],
          suite: ['pwscale'],
          timeout: 180,
        )
      endforeach
      pwscale_mpi_fault = executable(
        'test_pwscale_mpi_fault',
        'tests/test_pwscale_mpi_fault.c',
        c_args: common_c_args + pwscale_c_args,
        include_directories: inc,
        dependencies: pwscale_dep,
      )
      test(
        'pwscale-mpi-fault',
        python,
        args: [run_mpi_test, '2', pwscale_mpi_fault],
        suite: ['pwscale'],
        timeout: 30,
      )
      pwscale_collectives = executable(
        'test_pwscale_collectives',
        ['tests/test_pwscale_collectives.c', 'bench/pmpi_count.c'],
        c_args: common_c_args + pwscale_c_args,
        include_directories: [inc, include_directories('bench')],
        dependencies: pwscale_dep,
      )
      foreach np : ['2', '4']
        test(
          'pwscale-collectives-' + np,
          python,
          args: [run_mpi_test, np, pwscale_collectives],
          suite: ['pwscale'],
          timeout: 120,
        )
      endforeach
    endif
  endif
endif

summary(
  {
    'with_cpmd': get_option('with_cpmd'),
    'OpenCPMD linked': has_cpmd,
    'cpmd_root': cpmd_root != '' ? cpmd_root : 'none',
    'MPI (C)': mpi_c_dep.found(),
    'Sanitizers': get_option('b_sanitize'),
  },
  section: 'Backend',
  bool_yn: true,
)
summary(
  {
    'Tests': get_option('with_tests'),
    'Python wheel': get_option('with_python'),
    'readcon CON restart': get_option('with_readcon'),
    'pwscale scaffold': get_option('with_pwscale'),
    'pwscale CUDA': get_option('with_pwscale') and get_option(
      'with_pwscale_cuda',
    ),
    'MDI engine': mdi_header_ok,
    'LAMMPS plugin': not is_disabler(cpmdc_lammps_plugin),
    'GROMACS shim': not is_disabler(cpmdc_gromacs_lib),
    'i-PI C client': not is_disabler(cpmdc_ipi_exe),
  },
  section: 'Components',
  bool_yn: true,
)
