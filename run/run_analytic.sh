#! /bin/bash

source activate scppy

cd     run

python analytic.py -p 'problem_1' -v '01'
python analytic.py -p 'problem_2' -v '02'
