project('lj2d', 'cpp', default_options: ['cpp_std=c++17', 'warning_level=3'])

inc  = include_directories('src')
src  = ['src/main.cc', 'src/core/ecmc.cc']
args = []

if get_option('enable_snapshot')
  src  += ['src/modules/mod_snap.cc']
  args += ['-DENABLE_SNAPSHOT']
endif

if get_option('enable_order_dist')
  src  += ['src/modules/mod_order.cc']
  args += ['-DENABLE_ORDER_DIST']
endif

if get_option('enable_corr')
  src  += ['src/modules/mod_corr.cc']
  args += ['-DENABLE_CORR']
endif

executable('mc_lj2d', src, include_directories: inc, cpp_args: args)
