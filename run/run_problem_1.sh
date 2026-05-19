#! /bin/bash

source activate gmshpy

cd     run

python fem_2d_gmsh.py -p 'problem_1' -v '01'

python fem_2d.py      -p 'problem_1' -v '01'
