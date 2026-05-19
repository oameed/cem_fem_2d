#! /bin/bash

source activate gmshpy

cd     run

python fem_2d_gmsh.py -p 'problem_2' -v '02'  -lc 5e-2

python fem_2d.py -p      'problem_2' -v '02'
