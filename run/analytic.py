###################################
### FINITE ELEMENT METHOD (FEM) ###
### ANALYTIC SOLUTION PLOTTER   ###
### by: OAMEED NOAKOASTEEN      ###
###################################

import                   os
import                   numpy  as np
import                   scipy  as sp
from   matplotlib import pyplot as plt

def rJSON(filename):
    import json
    with open(filename, 'r') as file:
        x = json.load(file)
    return x

def plot_analytic_rectangle(params,paths):
    size_x       = 1000
    size_y       = int(size_x*params[1]['ratio'])
    size_base    = 8
    cmap         = 'jet' # viridis or # plasma or # inferno or # magma or # cividis
    fileformat   = 'png'
    x,y          = np.meshgrid(np.linspace(0,1                 , size_x),
                               np.linspace(0,params[1]['ratio'], size_y) )
    fr           = lambda m,n: np.sqrt(np.power(m,2)+np.power(n*(1/(params[1]['ratio'])),2))
    arr          = []
    tmp          = []
    for     m in range(1,10):
        for n in range(1,10):
            arr.append((m,n))
    tmp          = [fr(m,n) for m,n in arr]
    indeces      = np.argsort(tmp)
    arr          = [arr[i] for i in indeces]
    arr          = arr[:params[0][0]]
    for i, element in enumerate(arr):
        m, n     = element
        Az       = np.sin(m*(np.pi)*x)*np.sin(n*(np.pi/params[1]['ratio'])*y)
        filename = os.path.join(paths[0],params[1]['name'] + '_' + 'analytic' + '_' + str(i+1) + '.' + fileformat)
        fig, ax  = plt.subplots(figsize=(size_base,size_base*params[1]['ratio']))
        fig.subplots_adjust(left = 0, bottom = 0, right = 1, top = 1, wspace = 0, hspace = 0)
        ax.axis('off')
        ax.imshow(Az, cmap = cmap)
        fig.savefig(filename, format = fileformat, transparent = True)
        plt.close(fig)

def plot_analytic_circle(params,paths):
    def get_rectangular_from_cylindrical(r,p):
        size = r.shape
        x    = np.zeros(size)
        y    = np.zeros(size)
        for     i in range(size[0]):
            for j in range(size[1]):
                x[i,j] = r[i,j]*np.cos(p[i,j])
                y[i,j] = r[i,j]*np.sin(p[i,j])
        return x,y
    roots        = [[2.4048, 5.5201 , 8.6537 , 11.7915, 14.9309],
                    [3.8317, 7.0156 , 10.1735, 13.3237, 16.4706],
                    [5.1356, 8.4172 , 11.6198, 14.7960, 17.9598],
                    [6.3802, 9.7610 , 13.0152, 16.2235, 19.4094],
                    [7.5883, 11.0647, 14.3725, 17.6160, 20.8269],
                    [8.7715, 12.3386, 15.7002, 18.9801, 22.2178] ]
    roots        = np.array(roots)
    size_r       = 100
    size_p       = 100
    size_base    = 4
    cmap         = 'jet' # viridis or # plasma or # inferno or # magma or # cividis
    fileformat   = 'png'
    r,p          = np.meshgrid(np.linspace(0, 1      , size_r),
                               np.linspace(0, 2*np.pi, size_p) )
    x,y          = get_rectangular_from_cylindrical(r,p)
    arr          = []
    tmp          = []
    for     i in range(roots.shape[0]):
        for j in range(roots.shape[1]):
            arr.append((i,j+1))
            tmp.append(roots[i,j])
    indeces      = np.argsort(tmp)
    arr          = [arr[i] for i in indeces]
    arr          = arr[:params[0][0]]
    for i, element in enumerate(arr):
        m, n     = element
        chi_m_n  = roots[m,n-1]
        Az       = sp.special.jv(m,chi_m_n*r)*np.cos(m*p)
        filename = os.path.join(paths[0],params[1]['name'] + '_' + 'analytic' + '_' + str(i+1) + '.' + fileformat)
        fig, ax  = plt.subplots(figsize = (size_base,size_base), subplot_kw={"projection": "3d"})
        fig.subplots_adjust(left = 0, bottom = 0, right = 1, top = 1, wspace = 0, hspace = 0)
        ax.axis('off')
        ax.view_init(elev = 90, azim = -90)
        ax.plot_surface(x,y,Az, cmap = cmap, antialiased = False)
        fig.savefig(filename, format = fileformat, transparent = True)
        plt.close(fig)

def initialize_run():
    # params[0][0]: number of solutions to plot
    # params[0][1]: problem type
    # params[1][*]: dictionay containing structure information
    import argparse
    parser     = argparse.ArgumentParser()
    parser.add_argument('-p' , type = str, required = True)
    parser.add_argument('-v' , type = str, required = True)
    parser.add_argument('-n' , type = int, default  = 3   )
    args       = parser.parse_args()
    structure  = rJSON(args.p + '.json')
    params     = [[args.n,args.p],
                  structure       ]
    paths      = [os.path.join('..','experiments',args.v)]
    plot_func  = {'rectangle' : plot_analytic_rectangle ,
                  'circle'    : plot_analytic_circle     }
    return params, paths, plot_func[structure['name']]


def main():
    params, paths, plotter = initialize_run()
    
    plotter(params,paths)
    
    print("Finished Plotting Analytic!")

if __name__ == "__main__":
    main()
