# flash2opmd

[![docs](https://img.shields.io/badge/docs-flash2opmd--docs-blue)](https://denisbertini.github.io/flash2opmd-docs/)

Bit-exact converter from FLASH HDF5 plotfiles/checkpoints to openPMD
(ADIOS2 BP5). No FLASH installation needed.

```sh
./build/flash2opmd --info -i las_hdf5_plt_cnt_0000
./build/flash2opmd -i las_hdf5_plt_cnt_0000 -o out/
./build/flash2validate 'out/simData_%07T.bp' las_hdf5_plt_cnt_0000
```

Docs: https://denisbertini.github.io/flash2opmd-docs/ · GPL-3.0-only
