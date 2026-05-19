###################################
### FINITE ELEMENT METHOD (FEM) ###
### MESH GENERATION USING GMSH  ###
### by: OAMEED NOAKOASTEEN      ###
###################################

import os
import numpy as np
import gmsh

def rJSON(filename):
    import json
    with open(filename, 'r') as file:
        x = json.load(file)
    return x

def mesh_generator_rectangle(params,paths, visualize = False):
    gmsh.initialize()                                                  # INITIALIZE GMSH
    gmsh.option.setNumber("General.Terminal"   , 1   )                 # MAKE VERBOSE
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.15)                 # SET MESH OUTPUT VERSION
    gmsh.model.add(params[1]['name'])                                  # ADD MODEL
    gmsh.model.geo.addPoint(0, 0                 , 0, params[0][0], 1) # BOTTOM LEFT  CORNER
    gmsh.model.geo.addPoint(1, 0                 , 0, params[0][0], 2) # BOTTOM RIGHT CORNER
    gmsh.model.geo.addPoint(1, params[1]['ratio'], 0, params[0][0], 3) # TOP    RIGHT CORNER
    gmsh.model.geo.addPoint(0, params[1]['ratio'], 0, params[0][0], 4) # TOP    LEFT  CORNER
    gmsh.model.geo.addLine(1, 2, 1)
    gmsh.model.geo.addLine(2, 3, 2)
    gmsh.model.geo.addLine(3, 4, 3)
    gmsh.model.geo.addLine(4, 1, 4)
    gmsh.model.geo.addCurveLoop([1,2,3,4], 1)
    gmsh.model.geo.addPlaneSurface([1],1)
    gmsh.model.addPhysicalGroup(1, [1], params[1]['physical_grpup_1d_tag_1'])
    gmsh.model.addPhysicalGroup(1, [2], params[1]['physical_grpup_1d_tag_2'])
    gmsh.model.addPhysicalGroup(1, [3], params[1]['physical_grpup_1d_tag_3'])
    gmsh.model.addPhysicalGroup(1, [4], params[1]['physical_grpup_1d_tag_4'])
    gmsh.model.addPhysicalGroup(2, [1], params[1]['physical_grpup_2d_tag_1'])
    gmsh.model.geo.synchronize() 
    gmsh.model.mesh.generate(2)                                        # GENERATE 2D MESH
    if visualize:
        gmsh.fltk.run()                                                # VISUALIZE MESH
    gmsh.write(os.path.join(paths[0], params[1]['name'] + '.msh'))     # SAVE MESH FILE
    gmsh.finalize()                                                    # FINALIZE GMSH
    
def mesh_generator_circle(params,paths, visualize = False):
    gmsh.initialize()                                                  # INITIALIZE GMSH
    gmsh.option.setNumber("General.Terminal"   ,1   )                  # MAKE VERBOSE
    gmsh.option.setNumber("Mesh.MshFileVersion",4.15)                  # SET MESH OUTPUT VERSION
    gmsh.model.add(params[1]['name'])                                  # ADD MODEL
    gmsh.model.geo.addPoint( 0, 0, 0, params[0][0], 1)       
    gmsh.model.geo.addPoint(-1, 0, 0, params[0][0], 2)
    gmsh.model.geo.addPoint( 1, 0, 0, params[0][0], 3)
    gmsh.model.geo.addCircleArc(2,1,3,1)
    gmsh.model.geo.addCircleArc(3,1,2,2)
    gmsh.model.geo.addCurveLoop([1,2],1)
    gmsh.model.geo.addPlaneSurface([1], 1)
    gmsh.model.addPhysicalGroup(1, [1,2], params[1]['physical_grpup_1d_tag_1']) 
    gmsh.model.addPhysicalGroup(2, [1  ], params[1]['physical_grpup_2d_tag_1'])
    gmsh.model.geo.synchronize() 
    gmsh.model.mesh.generate(2)                                        # GENERATE 2D MESH
    if visualize:
        gmsh.fltk.run()                                                # VISUALIZE MESH
    gmsh.write(os.path.join(paths[0], params[1]['name'] + '.msh'))     # SAVE MESH FILE
    gmsh.finalize()                                                    # FINALIZE GMSH

def mesh_generator_stripline(params,paths, visualize = False):
    cx = params[1]['strip_center_x']
    cy = params[1]['strip_center_y']
    w  = params[1]['strip_w'       ]
    t  = params[1]['strip_t'       ]
    gmsh.initialize()                                                  # INITIALIZE GMSH
    gmsh.option.setNumber("General.Terminal"   ,1   )                  # MAKE VERBOSE
    gmsh.option.setNumber("Mesh.MshFileVersion",4.15)                  # SET MESH OUTPUT VERSION
    gmsh.model.add(params[1]['name'])                                  # ADD MODEL
    gmsh.model.geo.addPoint(0     ,0     , 0, 2*params[0][0], 1)       # BOUNDING BOX: BOTTOM LEFT
    gmsh.model.geo.addPoint(1     ,0     , 0, 2*params[0][0], 2)       # BOUNDING BOX: BOTTOM RIGHT
    gmsh.model.geo.addPoint(1     ,1     , 0, 2*params[0][0], 3)       # BOUNDING BOX: TOP    RIGHT
    gmsh.model.geo.addPoint(0     ,1     , 0, 2*params[0][0], 4)       # BOUNDING BOX: TOP    LEFT
    gmsh.model.geo.addPoint(cx-w/2,cy-t/2, 0,   params[0][0], 5)       # STRIP       : BOTTOM LEFT
    gmsh.model.geo.addPoint(cx+w/2,cy-t/2, 0,   params[0][0], 6)       # STRIP       : BOTTOM RIGHT
    gmsh.model.geo.addPoint(cx+w/2,cy+t/2, 0,   params[0][0], 7)       # STRIP       : TOP    RIGHT
    gmsh.model.geo.addPoint(cx-w/2,cy+t/2, 0,   params[0][0], 8)       # STRIP       : TOP    LEFT
    gmsh.model.geo.addLine (1,2,1)
    gmsh.model.geo.addLine (2,3,2)
    gmsh.model.geo.addLine (3,4,3)
    gmsh.model.geo.addLine (4,1,4)
    gmsh.model.geo.addLine (5,6,5)
    gmsh.model.geo.addLine (6,7,6)
    gmsh.model.geo.addLine (7,8,7)
    gmsh.model.geo.addLine (8,5,8)
    gmsh.model.geo.addCurveLoop([1,2,3,4],1)
    gmsh.model.geo.addCurveLoop([5,6,7,8],2)
    gmsh.model.geo.addPlaneSurface([1,2], 1) 
    gmsh.model.addPhysicalGroup(1, [1,2,3,4], params[1]['physical_grpup_1d_tag_1']) 
    gmsh.model.addPhysicalGroup(1, [5,6,7,8], params[1]['physical_grpup_1d_tag_2'])
    gmsh.model.addPhysicalGroup(2, [1]      , params[1]['physical_grpup_2d_tag_1']) 
    gmsh.model.geo.synchronize() 
    gmsh.model.mesh.generate(2)                                        # GENERATE 2D MESH
    if visualize:
        gmsh.fltk.run()                                                # VISUALIZE MESH
    gmsh.write(os.path.join(paths[0], params[1]['name'] + '.msh'))     # SAVE MESH FILE
    gmsh.finalize()                                                    # FINALIZE GMSH

def mesh_generator_coax(params,paths, visualize = False):
    a       = params[1]['inner_radius']
    gmsh.initialize()                                                  # INITIALIZE GMSH
    gmsh.option.setNumber("General.Terminal"   ,1   )                  # MAKE VERBOSE
    gmsh.option.setNumber("Mesh.MshFileVersion",4.15)                  # SET MESH OUTPUT VERSION
    gmsh.model.add(params[1]['name'])                                  # ADD MODEL
    gmsh.model.geo.addPoint    ( 0, 0, 0, params[0][0], 1)
    gmsh.model.geo.addPoint    (-1, 0, 0, params[0][0], 2)
    gmsh.model.geo.addPoint    ( 1, 0, 0, params[0][0], 3)
    gmsh.model.geo.addPoint    (-a, 0, 0, params[0][0], 4)
    gmsh.model.geo.addPoint    ( a, 0, 0, params[0][0], 5)
    gmsh.model.geo.addCircleArc(2,1,3,1)
    gmsh.model.geo.addCircleArc(3,1,2,2)
    gmsh.model.geo.addCircleArc(4,1,5,3)
    gmsh.model.geo.addCircleArc(5,1,4,4)
    gmsh.model.geo.addCurveLoop([1,2],1)
    gmsh.model.geo.addCurveLoop([3,4],2)
    gmsh.model.geo.addPlaneSurface([1,2], 1)
    gmsh.model.addPhysicalGroup(1, [1,2], params[1]['physical_grpup_1d_tag_1']) 
    gmsh.model.addPhysicalGroup(1, [3,4], params[1]['physical_grpup_1d_tag_2']) 
    gmsh.model.addPhysicalGroup(2, [1  ], params[1]['physical_grpup_2d_tag_1']) 
    gmsh.model.geo.synchronize() 
    gmsh.model.mesh.generate(2)                                        # GENERATE 2D MESH
    if visualize:
        gmsh.fltk.run()                                                # VISUALIZE MESH
    gmsh.write(os.path.join(paths[0], params[1]['name'] + '.msh'))     # SAVE MESH FILE
    gmsh.finalize()                                                    # FINALIZE GMSH

def mesh_generator_microstrip(params,paths, visualize = False):
    cx = params[1]['strip_center_x']
    cy = params[1]['strip_center_y']
    w  = params[1]['strip_w'       ]
    t  = params[1]['strip_t'       ]
    gmsh.initialize()                                                  # INITIALIZE GMSH
    gmsh.option.setNumber("General.Terminal"   ,1   )                  # MAKE VERBOSE
    gmsh.option.setNumber("Mesh.MshFileVersion",4.15)                  # SET MESH OUTPUT VERSION
    gmsh.model.add(params[1]['name'])                                  # ADD MODEL 
    gmsh.model.geo.addPoint(0      , 0     , 0, 2*params[0][0], 1 )    # BOUNDING BOX: BOTTOM LEFT
    gmsh.model.geo.addPoint(1      , 0     , 0, 2*params[0][0], 2 )    # BOUNDING BOX: BOTTOM RIGHT
    gmsh.model.geo.addPoint(1      , cy-t/2, 0,   params[0][0], 3 )    # DIELECTRIC  : TOP    RIGHT
    gmsh.model.geo.addPoint(1      , 1     , 0, 2*params[0][0], 4 )    # BOUNDING BOX: TOP    RIGHT
    gmsh.model.geo.addPoint(0      , 1     , 0, 2*params[0][0], 5 )    # BOUNDING BOX: TOP    LEFT
    gmsh.model.geo.addPoint(0      , cy-t/2, 0,   params[0][0], 6 )    # DIELECTRIC  : TOP    LEFT
    gmsh.model.geo.addPoint(cx-w/2 , cy-t/2, 0,   params[0][0], 7 )    # STRIP       : BOTTOM LEFT
    gmsh.model.geo.addPoint(cx+w/2 , cy-t/2, 0,   params[0][0], 8 )    # STRIP       : BOTTOM RIGHT
    gmsh.model.geo.addPoint(cx+w/2 , cy+t/2, 0,   params[0][0], 9 )    # STRIP       : TOP    RIGHT
    gmsh.model.geo.addPoint(cx-w/2 , cy+t/2, 0,   params[0][0], 10)    # STRIP       : TOP    LEFT
    gmsh.model.geo.addLine (1 , 2 , 1 )
    gmsh.model.geo.addLine (2 , 3 , 2 )
    gmsh.model.geo.addLine (3 , 4 , 3 )
    gmsh.model.geo.addLine (4 , 5 , 4 )
    gmsh.model.geo.addLine (5 , 6 , 5 )
    gmsh.model.geo.addLine (6 , 1 , 6 )
    gmsh.model.geo.addLine (7 , 8 , 7 )
    gmsh.model.geo.addLine (8 , 9 , 8 )
    gmsh.model.geo.addLine (9 , 10, 9 )
    gmsh.model.geo.addLine (10, 7 , 10)
    gmsh.model.geo.addLine (3 , 8 , 11)
    gmsh.model.geo.addLine (7 , 6 , 12)
    gmsh.model.geo.addCurveLoop   ([1,2,11,-7 , 12, 6       ],1)
    gmsh.model.geo.addCurveLoop   ([3,4,5 ,-12,-10,-9,-8,-11],2)
    gmsh.model.geo.addPlaneSurface([1],1)
    gmsh.model.geo.addPlaneSurface([2],2)
    gmsh.model.addPhysicalGroup(1, [1 ,2 ,3,4 ,5,6], params[1]['physical_grpup_1d_tag_1'])
    gmsh.model.addPhysicalGroup(1, [7 ,8 ,9,10    ], params[1]['physical_grpup_1d_tag_2'])
    gmsh.model.addPhysicalGroup(1, [11,12         ], params[1]['physical_grpup_1d_tag_3'])
    gmsh.model.addPhysicalGroup(2, [2]             , params[1]['physical_grpup_2d_tag_1'])
    gmsh.model.addPhysicalGroup(2, [1]             , params[1]['physical_grpup_2d_tag_2'])
    gmsh.model.geo.synchronize() 
    gmsh.model.mesh.generate(2)                                        # GENERATE 2D MESH
    if visualize:
        gmsh.fltk.run()                                                # VISUALIZE MESH
    gmsh.write(os.path.join(paths[0], params[1]['name'] + '.msh'))     # SAVE MESH FILE
    gmsh.finalize()                                                    # FINALIZE

def initialize_run():
    # params[0][0]: mesh size (lc) close to the point
    # params[0][1]: visualize mesh
    # params[0][2]: problem type
    # params[1][*]: dictionay containing structure information
    import argparse
    import shutil
    parser     = argparse.ArgumentParser()
    parser.add_argument('-p' , type = str  , required = True       )
    parser.add_argument('-v' , type = str  , required = True       )
    parser.add_argument('-i' ,               action   ='store_true')
    parser.add_argument('-lc', type = float, default  = 2e-2       )
    args       = parser.parse_args()
    structure  = rJSON(args.p + '.json')
    params     = [[args.lc, args.i, args.p],
                  structure                 ]
    paths      = [os.path.join('..','experiments',args.v)]
    mesh_func  = {'rectangle' : mesh_generator_rectangle ,
                  'circle'    : mesh_generator_circle    ,
                  'stripline' : mesh_generator_stripline ,
                  'coax'      : mesh_generator_coax      ,
                  'microstrip': mesh_generator_microstrip }
    shutil.rmtree(paths[0], ignore_errors = True)
    for path in paths:
        os.makedirs(path)
    return params, paths, mesh_func[structure['name']]


def main():
    params, paths, mesh_generator = initialize_run()
    
    mesh_generator(params,paths, visualize = params[0][1])
    
    print("Finished Generating Mesh!")

if __name__ == "__main__":
    main()
