project('clivus', 'c', 'fortran',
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
  input: 'src/clivus/_lem.f90',
  output: ['_lemmodule.c', '_lem-f2pywrappers.f'],
  command: [py, '-m', 'numpy.f2py', '@INPUT@', '-m', '_lem', '--lower'])

py.extension_module('_lem',
  ['src/clivus/_lem.f90', lem_module,
   incdir_f2py / 'fortranobject.c'],
  dependencies: [py.dependency(), np_dep],
  install: true,
  subdir: 'clivus')

py.install_sources(
  'src/clivus/data/__init__.py',
  'src/clivus/data/aaigrid.py',
  subdir: 'clivus/data')

py.install_sources(
  'src/clivus/__main__.py',
  'src/clivus/__init__.py',
  'src/clivus/config.py',
  'src/clivus/cli.py',
  'src/clivus/analysis.py',
  'src/clivus/plot.py',
  'src/clivus/hydro.py',
  'src/clivus/log.py',
  'src/clivus/lem.py',
  'src/clivus/model.py',
  'src/clivus/bezier.py',
  'src/clivus/search.py',
  subdir: 'clivus')

install_data(
  'src/clivus/data/defaults.toml',
  'src/clivus/data/slope.yaml',
  install_dir: py.get_install_dir() / 'clivus')
