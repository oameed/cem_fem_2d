# FEM for 2D Problems with [Gmsh](https://gmsh.info/)  

* This project demonstrates application of the Finite Element Method (FEM), using **_Linear Elements_**, to the following problems: 
  * The Ez distribution for the TMz mode (Dirichlet B.C.) of 2D rectangular and circular cavities  
  * The 2D distribution of electrostatic potential (Dirichlet B.C.) for shielded stripline, coaxial cable and microstrip geometries
  * Electrostatic potential distribution in source-less region  
  * A simple 1D PDE  
    _This problem is presented in Example 3.2.1 (and the analytical solution is given in Eq. 2.5.16) of Ref [2]._  

* This project uses [`python-gmsh`](https://anaconda.org/channels/conda-forge/packages/python-gmsh/overview) version 4.15 for **mesh generation** and **post-processing**.
  
## References

[1]. 2006. Polycarpou. Introduction to the FEM in Electromagnetics  
[2]. 2006. Reddy. An Introduction to the FEM. 3rd Edition  
[3]. 2002. Jin. The FEM in Electromagnetics. 2nd Edition  

## About Gmsh

[**_Gmsh Reference Manual_**](https://gmsh.info/doc/texinfo/gmsh.html)  
* [5.4. Post-Processing Scripting Commands](https://gmsh.info/doc/texinfo/gmsh.html#Post_002dprocessing-scripting-commands)  
* [9. Gmsh plugins](https://gmsh.info/doc/texinfo/gmsh.html#Gmsh-plugins)  
* [10.1. MSH File Format](https://gmsh.info/doc/texinfo/gmsh.html#MSH-file-format)  

## How to Run

* To run simulations (with Problem 1 as an example):  
  1. `cd` to project's main directory  
  2. `./run/run_problem_1.sh`
  3. Use the GUI to view the solutions/mesh

## Problem 1: TMz Mode (Ez) of a 2D Rectangular Cavity

|     |     |     |
|:---:|:---:|:---:|
|**Mode 1**   |**Mode 2**    |**Mode 3**    |
|![][fig_1_1] | ![][fig_1_2] | ![][fig_1_3] |

[fig_1_1]:experiments/01/rectangle_1.png
[fig_1_2]:experiments/01/rectangle_2.png
[fig_1_3]:experiments/01/rectangle_3.png

## Problem 2: TMz Mode (Ez) of a 2D Circular Cavity

|     |     |     |
|:---:|:---:|:---:|
|**Mode 1**   |**Mode 2**    |**Mode 3**    |
|![][fig_2_1] | ![][fig_2_2] | ![][fig_2_3] |

[fig_2_1]:experiments/02/circle_1.png
[fig_2_2]:experiments/02/circle_2.png
[fig_2_3]:experiments/02/circle_3.png

## Problem x: Transmission Lines

|     |     |     |
|:---:|:---:|:---:|
|**The Stripline** |**The Coax**  |**The Microstrip** |
|![][fig_x_1]      | ![][fig_x_2] | ![][fig_x_3]      |

[fig_x_1]:experiments/03/stripline_1.png
[fig_x_2]:experiments/04/coax_1.png
[fig_x_3]:experiments/05/microstrip_1.png



