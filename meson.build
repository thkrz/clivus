project('sstab', 'c', 'fortran',
  version: '0.1.0',
  default_options: ['warning_level=2'])

py = import('python').find_installation(pure: false)

incdir_numpy = run_command(py,
  ['-c', 'import numpy; print(numpy.get_include())'],
  check: true).stdout().strip()
incdir_f2py = run_command(py,
  ['-c', 'import numpy.f2py; print(numpy.f2py.get_include())'],
  check: true).stdout().strip()

np_dep = declare_dependency(
  compile_args: ['-I' + incdir_numpy, '-I' + incdir_f2py])

lem_module = custom_target('_lem_module',
  input: 'src/sstab/_lem.f90',
  output: ['_lemmodule.c', '_lem-f2pywrappers.f'],
  command: [py, '-m', 'numpy.f2py', '@INPUT@', '-m', '_lem', '--lower'])

py.extension_module('_lem',
  ['src/sstab/_lem.f90', lem_module,
   incdir_f2py / 'fortranobject.c'],
  dependencies: [py.dependency(), np_dep],
  install: true,
  subdir: 'sstab')

py.install_sources(
  'src/sstab/data/__init__.py',
  'src/sstab/data/aaigrid.py',
  subdir: 'sstab/data')

py.install_sources(
  'src/sstab/__main__.py',
  'src/sstab/__init__.py',
  'src/sstab/config.py',
  'src/sstab/cli.py',
  'src/sstab/analysis.py',
  'src/sstab/plot.py',
  'src/sstab/hydro.py',
  'src/sstab/log.py',
  'src/sstab/lem.py',
  'src/sstab/model.py',
  'src/sstab/bezier.py',
  'src/sstab/search.py',
  subdir: 'sstab')

install_data(
  'src/sstab/data/defaults.toml',
  'src/sstab/data/slope.yaml',
  install_dir: py.get_install_dir() / 'sstab')
