project('pystet', 'c', 'fortran',
  version: '0.1.0',
  meson_version: '>=1.1.0',
  default_options: ['warning_level=0']
)

# Enforce STET's required legacy compiler flags globally
add_project_arguments('-ffree-line-length-none', '-ffixed-line-length-132', '-fallow-argument-mismatch', '-std=legacy', '-cpp', language: 'fortran')

py_mod = import('python')
py = py_mod.find_installation(pure: false)

# standard cross-platform MPI dependency
# Try standard cross-platform MPI dependency first (Works natively on Linux/Mac)
mpi_dep = dependency('mpi', language: 'fortran', required: false)
if not mpi_dep.found()
    if host_machine.system() == 'windows'
        message('Applying Windows MS-MPI fallback...')
        fc = meson.get_compiler('fortran')
        
        # Dynamically ask gcc where its sysroot is so we don't hardcode MSYS2 paths
        cc = meson.get_compiler('c')
        sysroot_cmd = run_command(cc.cmd_array() + ['-print-sysroot'], check: true)
        sysroot = sysroot_cmd.stdout().strip()
        
        # If sysroot is empty, fallback to asking where a standard header is
        if sysroot == ''
             header_cmd = run_command(cc.cmd_array() + ['-print-file-name=include'], check: true)
             msys_inc = header_cmd.stdout().strip()
        else
             msys_inc = sysroot / 'include'
        endif
        
        # Or even simpler since we are in MSYS2, we can just find where mpif.h is directly:
        mpif_loc = run_command('sh', '-c', 'cygpath -w /ucrt64/include', check: false).stdout().strip()

        msmpi = fc.find_library('msmpi', required: true)
        msmpifec = fc.find_library('msmpifec', required: true)
        
        mpi_dep = declare_dependency(
             dependencies: [msmpi, msmpifec], 
             compile_args: ['-I' + mpif_loc]
        )
    else
        error('MPI could not be found via pkg-config or system wrappers.')
    endif
endif

# NumPy f2py includes
incdir_numpy = run_command(py,
  ['-c', 'import os; os.chdir(".."); import numpy; print(numpy.get_include())'],
  check : true
).stdout().strip()

incdir_f2py = run_command(py,
    ['-c', 'import os; os.chdir(".."); import numpy.f2py; print(os.path.dirname(numpy.f2py.__file__))'],
    check : true
).stdout().strip()

# Run f2py to generate the C wrapper
pystet_source = custom_target('pystetmodule.c',
  input : ['fortran_src/ModPyStet.f90'],
  output : ['_stet_coremodule.c', '_stet_core-f2pywrappers2.f90'],
  command : [py, '-m', 'numpy.f2py', '@INPUT@', '-m', '_stet_core', '--lower']
)

stet_sources = [
  'fortran_src/ModMpiOrig.f90', 'fortran_src/ModMpiInterfaces.f90',
  'fortran_src/ModMpiModified.f90', 'fortran_src/ModMpi.f90',
  'fortran_src/ModKind.f90', 'fortran_src/ModNumConst.f90', 'fortran_src/ModIoUnit.f90',
  'fortran_src/ModUtility.f90', 'fortran_src/ModUtility_c.c',
  'fortran_src/stet_stubs.c', 'fortran_src/ModConst.f90',
  'fortran_src/ModCoordTransform.f90', 'fortran_src/ModTimeConvert.f90',
  'fortran_src/ModReadParam.f90', 'fortran_src/ModPlanetConst.f90',
  'fortran_src/ModHdf5Utils_empty.f90', 'fortran_src/ModPlotFile.f90',
  'fortran_src/ModInterpolate.f90', 'fortran_src/ModTriangulate.f90',
  'fortran_src/CON_planet.f90', 'fortran_src/ModMath.f90',
  'fortran_src/ModIri90.f', 'fortran_src/ModMsis00.f',
  'fortran_src/ModGrid.f90', 'fortran_src/ModSeMpi.f90',
  'fortran_src/ModSeProduction.f90', 'fortran_src/ModSeCross.f90',
  'fortran_src/ModBackground.f90', 'fortran_src/ModSeState.f90',
  'fortran_src/ModSePlot.f90', 'fortran_src/geomag.f90',
  'fortran_src/stet_init.f90', 'fortran_src/stet_run.f90',
  'fortran_src/ModPyStet.f90'
]

# Compile the Python extension
py.extension_module('_stet_core',
  stet_sources + [pystet_source],
  incdir_f2py / 'src' / 'fortranobject.c',
  include_directories: [incdir_numpy, include_directories(incdir_f2py / 'src')],
  dependencies : [py.dependency(), mpi_dep],
  install : true,
  subdir: 'pystet'
)

# Install the Python wrapper script
py.install_sources(
  'src/pystet/__init__.py', 'src/pystet/io.py',
  subdir: 'pystet',
  pure: false
)

# Install the PW data directory
install_subdir(
  'src/pystet/PW',
  install_dir: py.get_install_dir(pure: false) / 'pystet'
)