#! /bin/bash

source activate gmshpy

cd     run

python fem_2d_gmsh.py -p 'problem_3' -v '03' -lc 1e-2

python fem_2d.py      -p 'problem_3' -v '03'
