import numpy as np
import sys

# Adaptação do codigo em matlab para Python

def feeldof(nd, nnel, ndof):
    index = np.zeros(nnel * ndof, dtype=int)
    k = 0
    for i in range(nnel):
        start = nd[i] * ndof 
        for j in range(ndof):
            index[k] = start + j
            k += 1
    return index

def fematiso(iopt, E, nu):
    if iopt == 1: 
        factor = E / (1 - nu**2)
        D = factor * np.array([
            [1, nu, 0],
            [nu, 1, 0],
            [0, 0, (1 - nu) / 2]
        ])
    else: 
        factor = E / ((1 + nu) * (1 - 2 * nu))
        D = factor * np.array([
            [1 - nu, nu, 0],
            [nu, 1 - nu, 0],
            [0, 0, (1 - 2 * nu) / 2]
        ])
    return D

def feeldst_cst(x, y, E, nu, t, iopt):

    mat_area = np.array([
        [1, x[0], y[0]],
        [1, x[1], y[1]],
        [1, x[2], y[2]]
    ])
    A = 0.5 * np.linalg.det(mat_area)
    
    b = np.zeros(3)
    c = np.zeros(3)
    
    b[0] = y[1] - y[2]
    b[1] = y[2] - y[0]
    b[2] = y[0] - y[1]
    
    c[0] = x[2] - x[1]
    c[1] = x[0] - x[2]
    c[2] = x[1] - x[0]

    B = np.zeros((3, 6))
    for i in range(3):
        B[0, 2*i]   = b[i]
        B[1, 2*i+1] = c[i]
        B[2, 2*i]   = c[i]
        B[2, 2*i+1] = b[i]
        
    B = B / (2 * A)

    D = fematiso(iopt, E, nu)
    K = np.dot(np.dot(B.T, D), B) * abs(A) * t
    
    return K, B, D

def feasmbl1(kk, k_elem, index):
    edof = len(index)
    for i in range(edof):
        ii = index[i]
        for j in range(edof):
            jj = index[j]
            kk[ii, jj] += k_elem[i, j]
    return kk

def feaplyc2(kk, ff, bcdof, bcval):
    n = len(bcdof)
    kk_mod = kk.copy()
    ff_mod = ff.copy()
    for i in range(n):
        c = bcdof[i] 
        kk_mod[c, :] = 0
        kk_mod[:, c] = 0
        kk_mod[c, c] = 1
        ff_mod[c] = bcval[i]
    return kk_mod, ff_mod

# Gerando a malha

def generate_mesh_3_manual(L, H):

    coords_list = [
        [0.0, 0.0],    
        [L/2.0, 0.0],  
        [L, 0.0],      
        [0.0, H],      
        [L, H]         
    ]
    gcoord = np.array(coords_list)
    num_nodes = 5
    
    nodes = np.array([
        [0, 1, 3],
        [1, 2, 4],
        [3, 1, 4]
    ], dtype=int)
    
    num_elems = 3
    
    return gcoord, nodes, num_nodes, num_elems


def generate_mesh_rect_split(L, H, n_rect_x, n_rect_y):
    nnx = n_rect_x + 1
    nny = n_rect_y + 1
    num_nodes = nnx * nny
    
    x = np.linspace(0, L, nnx)
    y = np.linspace(0, H, nny)
    X, Y = np.meshgrid(x, y)
    gcoord = np.column_stack((X.flatten(), Y.flatten()))
    
    num_elems = n_rect_x * n_rect_y * 2
    nodes = np.zeros((num_elems, 3), dtype=int)
    
    k = 0
    for j in range(n_rect_y):
        for i in range(n_rect_x):
            n1 = j * nnx + i
            n2 = n1 + 1
            n3 = n2 + nnx
            n4 = n1 + nnx
            nodes[k, :] = [n1, n2, n3]; k+=1
            nodes[k, :] = [n1, n3, n4]; k+=1
            
    return gcoord, nodes, num_nodes, num_elems

# solver

def solve_cst_case(description, mesh_type, nx=0, ny=0):
    # dados
    L, H = 6.0, 4.0
    F_load = 10000.0
    q_load = 5000.0
    t, E, nu, iopt = 1.0, 200e9, 0.3, 1

    if mesh_type == 'manual_3':
        gcoord, nodes, num_nodes, num_elems = generate_mesh_3_manual(L, H)
    else:
        gcoord, nodes, num_nodes, num_elems = generate_mesh_rect_split(L, H, nx, ny)
        
    ndof = 2
    
    # montagem
    sdof = num_nodes * ndof
    kk = np.zeros((sdof, sdof))
    ff = np.zeros(sdof)
    elem_data = [] 
    
    for i in range(num_elems):
        idx_nodes = nodes[i, :]
        xe = gcoord[idx_nodes, 0]
        ye = gcoord[idx_nodes, 1]
        
        ke, B, D = feeldst_cst(xe, ye, E, nu, t, iopt)
        elem_data.append((B, D))
        
        index = feeldof(idx_nodes, 3, ndof)
        kk = feasmbl1(kk, ke, index)
        
    # cargas
    right_nodes = [i for i in range(num_nodes) if abs(gcoord[i,0] - L) < 1e-5]
    right_nodes.sort(key=lambda idx: gcoord[idx, 1])
    
    if len(right_nodes) > 1:
        total_force = q_load * H * t

        for i in range(len(right_nodes)-1):
            n_bot = right_nodes[i]
            n_top = right_nodes[i+1]
            y_bot = gcoord[n_bot, 1]
            y_top = gcoord[n_top, 1]
            h_seg = abs(y_top - y_bot)
            f_seg = q_load * h_seg * t
            
            ff[n_bot * ndof] += f_seg / 2.0
            ff[n_top * ndof] += f_seg / 2.0

    
    x_target = L/2.0
    top_nodes = [i for i in range(num_nodes) if abs(gcoord[i,1] - H) < 1e-5]
    top_nodes.sort(key=lambda idx: gcoord[idx, 0])
    
    applied = False
    for node in top_nodes:
        if abs(gcoord[node, 0] - x_target) < 1e-5:
            ff[node * ndof + 1] -= F_load
            applied = True
            break
            
    if not applied:

        for i in range(len(top_nodes)-1):
            nl = top_nodes[i]
            nr = top_nodes[i+1]
            xl = gcoord[nl, 0]
            xr = gcoord[nr, 0]
            if xl <= x_target <= xr:
                prop = (x_target - xl) / (xr - xl)
                ff[nl*ndof+1] -= F_load * (1-prop)
                ff[nr*ndof+1] -= F_load * prop
                break

    left_nodes = [i for i in range(num_nodes) if abs(gcoord[i,0] - 0) < 1e-5]
    bcdof, bcval = [], []
    for node in left_nodes:
        bcdof.extend([node*ndof, node*ndof+1])
        bcval.extend([0.0, 0.0])
        
    kk_bc, ff_bc = feaplyc2(kk, ff, bcdof, bcval)

    disp = np.linalg.solve(kk_bc, ff_bc)
    
    # resultados
    maxDeslocamentoVertical = np.max(np.abs(disp[1::2]))
    maxTensaoNormal = 0.0
    for i in range(num_elems):
        idx = nodes[i, :]
        ue = disp[feeldof(idx, 3, ndof)]
        B, D = elem_data[i]
        stress = np.dot(D, np.dot(B, ue))
        if abs(stress[0]) > maxTensaoNormal:
            maxTensaoNormal = abs(stress[0])
            
    return {"desc": description, "nodes": num_nodes, "elems": num_elems, "maxDeslocamentoVertical": maxDeslocamentoVertical, "maxTensaoNormal": maxTensaoNormal}

if __name__ == "__main__":
    print("ANALISE DE CHAPAS - METODO CST (TRIANGULOS)")
    print("-" * 85)
    
    results = []
    
    results.append(solve_cst_case("3 Triangulos (Manual)", 'manual_3'))

    results.append(solve_cst_case("4 Triangulos", 'auto', 2, 1))
    
    results.append(solve_cst_case("8 Triangulos", 'auto', 2, 2))
    
    print("\n" + "="*85)
    print(f"{'TABELA DE RESULTADOS':^85}")
    print("="*85)
    print(f"{'MALHA':<25} | {'NOS':<5} | {'ELEMENTOS':<5} | {'MAX DESLOCAMENTO VERTICAL (m)':<18} | {'MAX TENSAO NORMAL (Pa)':<18}")
    print("-" * 85)
    for r in results:
        print(f"{r['desc']:<25} | {r['nodes']:<5} | {r['elems']:<5} | {r['maxDeslocamentoVertical']:<18.4e} | {r['maxTensaoNormal']:<18.2e}")
    print("-" * 85)