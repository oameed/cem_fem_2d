#########################################
### FINITE ELEMENT METHOD (FEM)       ###
### DIRICHLET BOUNDARY VALUE PROBLEMS ###
### by: OAMEED NOAKOASTEEN            ###
#########################################

import os
import numpy as np

def rJSON(filename):
    import json
    with open(filename, 'r') as file:
        x = json.load(file)
    return x

def rFILE(filename):
    with open(filename) as file:  
        x = [line.strip() for line in file.readlines()] 
    return x 

def parse_mesh_file(params,paths):
    def get_indeces_divider(fobj):
        dividers = [['$Entities', '$EndEntities'],
                    ['$Nodes'   , '$EndNodes'   ],
                    ['$Elements', '$EndElements'] ]
        return [[fobj.index(divider[0]), fobj.index(divider[1])] for divider in dividers]
    def get_list_from_string(string, spacer = ' '):
        def convert_to_number(x):
            try:
                value = int  (x)
            except ValueError:
                value = float(x)
            return value
        return [convert_to_number(x) for x in string.split(spacer)]
    def get_indeces(itmelist, start = 1, size_is_double = True):
        if size_is_double:
            multiplier = 2
        else:
            multiplier = 1
        indeces   = []
        length    = get_list_from_string(itmelist[0]    )[0]
        while len(indeces) < length:
            size  = get_list_from_string(itmelist[start])[3]*multiplier
            end   = start + size + 1
            indeces.append([start,end])
            start = end
        return indeces
    def find_index_of_tuple(list_of_tuples,item):
        items_from_list = [x for x,y in list_of_tuples]
        return items_from_list.index(item)
    def get_tags(entities):
        def get_mappings_0d(entities_0d, entities_1d):
            tags_0d     = [get_list_from_string(x)[0] for x in entities_0d]
            mappings_0d = []
            tmp         = []
            for i   in [10,11]:
                tmp     = tmp + [(abs(get_list_from_string(x)[i]),get_list_from_string(x)[8]) for x in entities_1d]
            for tag in tags_0d:
                 mappings_0d.append((tag, [tmp[i][1] for i,x in enumerate(tmp) if x[0] == tag]))
            return mappings_0d
        info           = get_list_from_string(entities[0])
        index_0d_start = 1
        index_0d_end   = index_0d_start + info[0]
        index_1d_start = index_0d_end
        index_1d_end   = index_1d_start + info[1]
        index_2d_start = index_1d_end
        index_2d_end   = index_2d_start + info[2]
        entities_0d    = entities[index_0d_start : index_0d_end]
        entities_1d    = entities[index_1d_start : index_1d_end]
        entities_2d    = entities[index_2d_start : index_2d_end]
        mappings_0d    = get_mappings_0d(entities_0d, entities_1d)
        mappings_1d    = [(get_list_from_string(x)[0],get_list_from_string(x)[8]) for x in entities_1d]
        mappings_2d    = [(get_list_from_string(x)[0],get_list_from_string(x)[8]) for x in entities_2d]
        return {0:mappings_0d, 1:mappings_1d, 2:mappings_2d}
    def get_nodes(nodes, tags):
        segments      = []
        nodeslist     = []
        indeces       = get_indeces(nodes)
        for i in range(len(indeces )):
            segment   = nodes[indeces[i][0]:indeces[i][1]]
            segments.append(segment)
        for i in range(len(segments)):
            info      = get_list_from_string(segments[i][0])
            index     = find_index_of_tuple(tags[info[0]],info[1])
            tag       = tags[info[0]][index][1]
            tag       = [tag for _ in range(info[3])]
            coords    = segments[i][info[3]+1:]
            coords    = [get_list_from_string(x) for x in coords]
            nodeslist = [*nodeslist, *[x for x in zip(coords,tag)]]
        return nodeslist
    def get_elements(elements,tags):
        indeces       = get_indeces(elements, size_is_double = False)
        segments      = []
        elementlist   = []
        for i in range(len(indeces )):
            segment     = elements[indeces[i][0]:indeces[i][1]]
            if get_list_from_string(segment[0])[0] == 2:
                segments.append(segment)
        for i in range(len(segments)):
            info        = get_list_from_string(segments[i][0])
            index       = find_index_of_tuple(tags[info[0]],info[1])
            tag         = tags[info[0]][index][1]
            tag         = [tag for _ in range(info[3])]
            nodes       = segments[i][1:]
            nodes       = [get_list_from_string(x)[1:] for x in nodes]
            nodes       = [[x-1 for x in node] for node in nodes]
            elementlist = [*elementlist, *[x for x in zip(nodes,tag)]]
        return elementlist
    fobj     = rFILE(os.path.join(paths[0], params[1]['name'] + '.msh'))
    indeces  = get_indeces_divider(fobj)
    tags     = get_tags    (fobj[indeces[0][0]+1:indeces[0][1]]      ) # map geometric tags to physical group tags
    nodes    = get_nodes   (fobj[indeces[1][0]+1:indeces[1][1]], tags)
    elements = get_elements(fobj[indeces[2][0]+1:indeces[2][1]], tags)
    return tags, nodes, elements

def get_physical_grpup_value_from_tag(dictionay,value):
    key = [x for x,y in dictionay.items() if y  == value][0]
    return dictionay[key + '_' + 'value']

def assemble_global_matrix(A,nodes,elements,params):
    def get_element_alpha_and_beta(element,params):
        eps0                = 8.85e-12
        mu0                 = 4*np.pi*1e-7
        k0SQ                = np.power(2*np.pi*params[1]['freq'],2) * mu0 * eps0
        partition_tag_value = get_physical_grpup_value_from_tag(params[1],element[1])
        epsr                = partition_tag_value[0]
        mur                 = partition_tag_value[1]
        alpha               = {'TMz': 1/mur      , 'Estatic': epsr}
        beta                = {'TMz': k0SQ * epsr, 'Estatic': 0   }
        return alpha[params[1]['em_problem_type']], beta[params[1]['em_problem_type']]
    def get_element_model(coords,alpha,beta):
        x1          = coords[0][0]
        y1          = coords[0][1]
        x2          = coords[1][0]
        y2          = coords[1][1]
        x3          = coords[2][0]
        y3          = coords[2][1]
        jacobian    = np.array([[x2-x1,y2-y1],
                                [x3-x1,y3-y1] ])
        surfaceAREA = 0.5 * np.linalg.det(jacobian)
        M11         = np.power(y2-y3,2) + np.power(x3-x2,2)
        M12         = (y2-y3)*(y3-y1)   + (x3-x2)*(x1-x3)
        M13         = (y2-y3)*(y1-y2)   + (x3-x2)*(x2-x1)
        M22         = np.power(y3-y1,2) + np.power(x1-x3,2)
        M23         = (y3-y1)*(y1-y2)   + (x1-x3)*(x2-x1)
        M33         = np.power(y1-y2,2) + np.power(x2-x1,2)
        M           = (-alpha/(4*surfaceAREA))*np.array([[M11,M12,M13],
                                                         [M12,M22,M23],
                                                         [M13,M23,M33] ])
        T           = (beta*surfaceAREA/12   )*np.array([[2  ,1  ,1  ],
                                                         [1  ,2  ,1  ],
                                                         [1  ,1  ,2  ] ])
        return M + T
    for i in range(len(elements)):
        coords      = [nodes[x][0] for x in elements[i][0]]
        alpha, beta = get_element_alpha_and_beta(elements[i],params)
        K           = get_element_model(coords,alpha,beta)
        for     u in range(3):
            for v in range(3):
                A[elements[i][0][u],elements[i][0][v]] += K[u,v]

def get_node_tag_value(nodes_known_indeces, tags_null, nodes, params):
    values            = []
    for i in nodes_known_indeces:
        if not isinstance(nodes[i][1], list):
            value     = get_physical_grpup_value_from_tag(params[1],nodes[i][1]   )
            values.append(value)
        else:
            tmp       = []
            for j in range(len(nodes[i][1])):
                if not nodes[i][1][j] in tags_null:
                    value = get_physical_grpup_value_from_tag(params[1],nodes[i][1][j])
                    tmp.append(value)
            values.append(np.mean(tmp))
    return values

def get_tags_boundary_null(tags,params):
    tags_boundary = [y for x,y in [*tags[0],*tags[1]]]
    tags_boundary = [x for x   in tags_boundary if not isinstance(x,list)]
    return [x for x in tags_boundary if get_physical_grpup_value_from_tag(params[1],x) == None]

def impose_dirichlet_BC(A,G,tags,nodes,params):
    tags_boundary       = [y for x,y in [*tags[0],*tags[1]]]
    tags_boundary_null  = get_tags_boundary_null(tags,params)
    tags_boundary       = [x for x   in tags_boundary    if not x in tags_boundary_null]
    nodes_known_indeces = [i for i,x in enumerate(nodes) if x[1]  in tags_boundary     ]
    nodes_known_values  = get_node_tag_value(nodes_known_indeces,tags_boundary_null,nodes,params)
    for i,v in zip(nodes_known_indeces,nodes_known_values):
        G += -v*A[:,i]
    A_solve             = np.delete(A      , nodes_known_indeces, axis = 0)
    A_solve             = np.delete(A_solve, nodes_known_indeces, axis = 1)
    G_solve             = np.delete(G      , nodes_known_indeces, axis = 0)
    return A_solve, G_solve, nodes_known_indeces

def solve_for_null_space(A,G,params):
    eigenvalues, eigenvectors = np.linalg.eig(A)
    eigenvectors              = [x for   x in np.transpose(eigenvectors)]
    indeces                   = [i for i,x in    enumerate(eigenvalues ) if abs(x) < params[0][0]]
    eigenvalues               = [eigenvalues [i] for i in indeces]
    eigenvectors              = [eigenvectors[i] for i in indeces]
    indeces                   = np.argsort([abs(x) for x in eigenvalues]).tolist()
    eigenvalues               = [eigenvalues [i] for i in indeces]
    eigenvectors              = [eigenvectors[i] for i in indeces]
    return eigenvectors

def solve_for_unique_solution(A,G,params):
    return [np.linalg.solve(A,G)]

def get_solution_complete(solution,tags,nodes,nodes_known_indeces,params):
    size                  = len(nodes)
    tags_boundary_null    = get_tags_boundary_null(tags,params)
    nodes_unknown_indeces = [i for i in range(size) if not i in nodes_known_indeces]
    nodes_known_values    = get_node_tag_value(nodes_known_indeces,tags_boundary_null,nodes,params)
    solution_complete     = []
    for sol in solution:
        G = np.zeros((size,))
        for i,v in zip(nodes_known_indeces  ,nodes_known_values):
            G[i] = v
        for i,v in zip(nodes_unknown_indeces,sol               ):
            G[i] = v
        solution_complete.append(G)
    return solution_complete

def postprocessing(solution,index,nodes,elements,params,paths):
    def get_data(solution,nodes,elements):
        def get_data_scalar(node_0,node_1,node_2,element,solution):
            return [node_0[0], node_1[0], node_2[0],
                    node_0[1], node_1[1], node_2[1],
                    node_0[2], node_1[2], node_2[2],  
                    solution[element[0]]           ,
                    solution[element[1]]           ,
                    solution[element[2]]            ]
        data = []
        for element, _ in elements:
            node_0, _ = nodes[element[0]]
            node_1, _ = nodes[element[1]]
            node_2, _ = nodes[element[2]]
            data      = data + get_data_scalar(node_0, node_1, node_2, element, solution)
        return data
    import gmsh
    filename = os.path.join(paths[0], params[1]['name'] + '_' + str(index+1))
    data     = get_data(solution,nodes,elements)
    gmsh.initialize()
    view     = gmsh.view.add('view')
    gmsh.view.addListData   (view, "ST", len(elements), data)
    gmsh.view.write         (view, filename + '.pos')
    gmsh.finalize()

def initialize_run():
    # params[0][0]: threshold for eigenvalue selection
    # params[0][1]: problem type
    # params[1][*]: dictionay containing structure information
    import argparse
    parser     = argparse.ArgumentParser()
    parser.add_argument('-p' , type = str  , required = True)
    parser.add_argument('-v' , type = str  , required = True)
    parser.add_argument('-e' , type = float, default  = 5e-2)
    args       = parser.parse_args()
    structure  = rJSON(args.p + '.json')
    params     = [[args.e,args.p],
                  structure       ]
    paths      = [os.path.join('..','experiments',args.v)]
    solver_opt = {0: solve_for_unique_solution, 1: solve_for_null_space}
    return params, paths, solver_opt


def main():
    params, paths, solver_opt = initialize_run()
     
    tags, nodes, elements     = parse_mesh_file(params,paths)
    
    A                         = np.zeros((len(nodes),len(nodes)))
    G                         = np.zeros((len(nodes),          ))
    assemble_global_matrix(A,nodes,elements,params)
    A, G, nodes_known_indeces = impose_dirichlet_BC(A,G,tags,nodes,params)
    
    solver                    = solver_opt[np.all(G==0)]
    solution                  = solver(A,G,params)
    solution                  = get_solution_complete(solution,tags,nodes,nodes_known_indeces,params)
    
    for index, sol in enumerate(solution):
        postprocessing(sol,index,nodes,elements,params,paths)
    
    print("Finished!")

if __name__ == "__main__":
    main()
