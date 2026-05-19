#########################################
### FINITE ELEMENT METHOD (FEM)       ###
### 1D FEM                            ###
### by: OAMEED NOAKOASTEEN            ###
#########################################

import os
import numpy as np

def analytic_solution(nodes):
    func = lambda x: (1/np.sin(1))*(np.sin(x)+2*np.sin(1-x))+np.power(x,2)-2
    return np.array([func(x) for x in nodes])

def forcing_function(x):
    return np.power(x,2)

def get_mesh():
    node_size = 100
    nodes     = np.linspace(0,1,node_size)
    elements  = [[i,i+1] for i in range(node_size-1)]
    return nodes, elements

def assemble_global_matrix(A,G,nodes,elements):
    def get_element_model(coords,alpha,beta):
        dx       =      coords[1] - coords[0]
        midpoint = 0.5*(coords[1] + coords[0])
        M        = (1/dx)*   alpha*np.array([[-1 , 1 ],
                                             [ 1 ,-1 ] ])
        T        = (1/6 )*dx*beta *np.array([[ 2 , 1 ],
                                             [ 1 , 2 ] ])
        f        = (1/2 )*dx*forcing_function(midpoint)*np.array([1,1])
        return M+T, f
    for i in range(len(elements)):
        coords = [nodes[x] for x in elements[i]]
        alpha  = 1
        beta   = 1
        K, f   = get_element_model(coords,alpha,beta)
        for     u in range(2):
            for v in range(2):
                A[elements[i][u],elements[i][v]] += K[u,v]
        for     u in range(2):
                G[elements[i][u]               ] += f[u  ]

def impose_dirichlet_BC(A,G,nodes):
    Ub      = 0
    Ue      = 0
    indeces = [0 ,-1]
    values  = [Ub,Ue]
    for i,v in zip(indeces,values):
        G += -v*A[:,i]
    A_solve = np.delete(A      , indeces, axis = 0)
    A_solve = np.delete(A_solve, indeces, axis = 1)
    G_solve = np.delete(G      , indeces, axis = 0)
    return A_solve, G_solve, [indeces, values]

def solver(A,G):
    return np.linalg.solve(A,G)

def get_solution_complete(solution,nodes_known):
    solution = solution.tolist()
    solution = [nodes_known[1][0]] + solution + [nodes_known[1][1]]
    return np.array(solution)

def plotter(nodes,solution,analytic_solution,paths):
    from matplotlib import pyplot as plt
    size_base  = 8
    fileformat = 'png'
    filename   = os.path.join(paths[0],'solution' + '.' + fileformat)
    fig, ax    = plt.subplots(figsize=(size_base,size_base))
    #fig.subplots_adjust(left = 0, bottom = 0, right = 1, top = 1, wspace = 0, hspace = 0)
    #ax.axis('off')
    ax.plot (np.array(nodes),solution               , linewidth = 3, label = 'Numerical')
    ax.plot (np.array(nodes),analytic_solution, '--', linewidth = 3, label = 'Analytic' )
    plt.legend()
    fig.savefig(filename, format = fileformat)
    plt.close(fig)

def initialize_run():
    import shutil
    import argparse
    parser     = argparse.ArgumentParser()
    parser.add_argument('-v', type = str, required = True)
    args       = parser.parse_args()
    params     = []
    paths      = [os.path.join('..','experiments',args.v)]
    shutil.rmtree(paths[0], ignore_errors = True)
    for path in paths:
        os.makedirs(path)
    return params, paths


def main():
    params, paths     = initialize_run()
         
    nodes , elements  = get_mesh()
    
    A                 = np.zeros((len(nodes),len(nodes)))
    G                 = np.zeros((len(nodes),          ))
    
    assemble_global_matrix(A,G,nodes,elements)
    A, G, nodes_known = impose_dirichlet_BC(A,G,nodes)
    
    solution          = solver(A,G)
    solution          = get_solution_complete(solution,nodes_known)
    
    plotter(nodes,solution,analytic_solution(nodes),paths)
    
    print("Finished!")

if __name__ == "__main__":
    main()
