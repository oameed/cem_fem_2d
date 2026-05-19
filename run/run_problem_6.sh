#! /bin/bash

source activate gmshpy

cd     run

python fem_2d_gmsh.py -p 'problem_6' -v '06'

python fem_2d.py      -p 'problem_6' -v '06'
