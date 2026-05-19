#! /bin/bash

source activate gmshpy

cd     run

python fem_2d_gmsh.py -p 'problem_5' -v '05' -lc 1e-2

python fem_2d.py      -p 'problem_5' -v '05'
