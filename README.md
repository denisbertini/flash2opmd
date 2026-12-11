# flash2opmd

[![docs](https://img.shields.io/badge/docs-flash2opmd--docs-blue)](https://denisbertini.github.io/flash2opmd-docs/)

Bit-exact converter from FLASH HDF5 plotfiles/checkpoints to openPMD
(ADIOS2 BP5). MPI-parallel. No FLASH installation needed.

```sh
cmake -S . -B build -DCMAKE_C_COMPILER=mpicc -DCMAKE_CXX_COMPILER=mpicxx \
      -DCMAKE_PREFIX_PATH="<openPMD>;<ADIOS2>" && cmake --build build -j
./build/flash2opmd --info -i las_hdf5_plt_cnt_0000
mpirun -n 4 ./build/flash2opmd -i las_hdf5_plt_cnt_0* -o out/
./build/flash2validate 'out/simData_%07T.bp' las_hdf5_plt_cnt_0000
```

Gate record: octree AMR run, 13 695 blocks / 3.96 M cells bit-exact;
checkpoint (44 vars), 54 780 blocks / 14 M cells, 0 failures.

Docs: [denisbertini.github.io/flash2opmd-docs](https://denisbertini.github.io/flash2opmd-docs/)
· format map: [MAPPING.md](MAPPING.md) · License: GPL-3.0-only
