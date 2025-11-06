import gurobipy as gp
from gurobipy import GRB
import numpy as np
import networkx as nx
import random


def solve_node_formulation(G, h):
    model = gp.Model("Ising_Node_Formulation")
    model.setParam('OutputFlag', 0)
    model.setParam('TimeLimit', 300)
    # Node variables: y[i] = 1 if spin +1, else 0
    y = model.addVars(G.nodes, vtype=GRB.BINARY, name="y")
    # Edge indicator variables: z[edge] = 1 if spins have different signs
    z = model.addVars(G.edges, vtype=GRB.BINARY, name="z")
    
    # Linearization constraints: z[i,j] = |y[i] - y[j]|
    model.addConstrs((z[i, j] >= y[i] - y[j] for i, j in G.edges), name = "linearization_1")
    model.addConstrs((z[i, j] >= y[j] - y[i] for i, j in G.edges), name = "linearization_2")
    model.addConstrs((z[i, j] <= y[i] + y[j] for i, j in G.edges), name = "linearization_3")
    model.addConstrs((z[i, j] <= 2 - y[i] - y[j] for i, j in G.edges), name = "linearization_4")
    
    # Objective
    obj =  h * gp.quicksum(y[i] for i in G.nodes) - gp.quicksum(G.edges[e]['weight'] * z[e] for e in G.edges) 
    
    model.setObjective(obj, GRB.MAXIMIZE)
        
    # Solve
    model.optimize()
    
    if model.status == GRB.OPTIMAL:
        # Extract spins from y variables
        spins = {}
        for i in G.nodes:
            if y[i].X > 0.5:
                spins[i] = 1
            else:
                spins[i] = -1
            
        # energy = -2 * model.objVal - sum(G.edges()[e]["weight"] for e in G.edges()) + h * G.number_of_nodes
        total_J = sum(data['weight'] for u, v, data in G.edges(data=True))
        energy = -2 * model.objVal - total_J + h * G.number_of_nodes()
        return spins, energy, model.objVal, model.Runtime
    else:   
        return None, None, None, None





def build_new_graph(G, h):
    
    ghost_node = len(G.nodes)
    
    new_nodes = [(i, "normal") for i in list(G.nodes)]
    new_nodes.append((ghost_node, "fantasma"))
    new_edges_ghost = [(ghost_node, i, -h, "fantasma") for i in G.nodes]
    new_edges_inte = [(e[0], e[1], -G.edges[e]['weight'], "normal") for e in G.edges]

    new_edges = new_edges_inte + new_edges_ghost
    
    new_G = nx.Graph()
    [new_G.add_node(i[0], label = i[1]) for i in new_nodes]
    [new_G.add_edge(e[0], e[1], weight = e[2], label = e[3]) for e in new_edges]

    return new_G






def build_double_graph(G, x_dict):
    
    doubled_G = nx.Graph()
    
    # Nodos: cada nodo v tiene dos copias: (v, 0) y (v, 1)
    for v in G.nodes:
        doubled_G.add_node((v, 0))
        doubled_G.add_node((v, 1))
        
    # Agregar aristas con pesos apropiados
    for e in G.edges:
        
        # Aristas dentro de la primera copia: peso = x_val
        doubled_G.add_edge((e[0], 0), (e[1], 0), weight = abs(x_dict[e]))
        
        # Aristas dentro de la segunda copia: peso = x_val
        doubled_G.add_edge((e[0], 1), (e[1], 1), weight = abs(x_dict[e]))
        
        # Aristas cruzadas: peso = 1 - x_val
        doubled_G.add_edge((e[0], 0), (e[1], 1), weight = abs(1 - x_dict[e]))
        doubled_G.add_edge((e[0], 1), (e[1], 0), weight = abs(1 - x_dict[e]))
    
    return doubled_G




def barahona_mahjoub_separation(G, x_variables, max_violations=5):
    """
    Algoritmo exacto de Barahona-Mahjoub para separación de cycle inequalities.
    
    Args:
        H: Grafo extendido (con ghost node si h != 0)
        x_vals: Diccionario {edge: value} con solución actual
        ghost_node: Índice del ghost node (None si no hay campo magnético)
        max_violations: Máximo número de desigualdades violadas a retornar
    
    Returns:
        Lista de expresiones Gurobi para las cycle inequalities violadas
    """
    doubled_G = build_double_graph(G, x_variables)
    
    
    # PASO 3: Calcular caminos más cortos
    # ------------------------------------
    violated_inequalities = []
    
    for i in G.nodes:
        try:
            path_length = nx.dijkstra_path_length(
                doubled_G, 
                source=(i, 0), 
                target=(i, 1),
                weight='weight'
            )
            path = nx.dijkstra_path(
                doubled_G,
                source=(i, 0),
                target=(i, 1),
                weight='weight'
            )
        except nx.NetworkXNoPath:
            # No hay camino, continuar
            continue

        
        # PASO 4: Verificar si hay violación
        # -----------------------------------
        if path_length < 1.0 - 1e-6:  # Tolerancia numérica
            # ¡Encontramos un ciclo violado!
            cycle = extract_cycle_from_path(path, G, x_variables)
            # print(cycle)
            # print('cc')
            
            if cycle is not None:
                violated_inequalities.append(cycle)
                
                if len(violated_inequalities) >= max_violations:
                    break
    
    return violated_inequalities





def extract_cycle_from_path(path, G, x_vals):
    """
    Extraer el ciclo del grafo original y la desigualdad violada
    a partir del camino en el grafo duplicado.
    
    Args:
        path: Lista de nodos en el camino del grafo duplicado
        H: Grafo original extendido
        x_vals: Valores actuales de las variables
        ghost_node: Índice del ghost node
    
    Returns:
        Expresión Gurobi para la cycle inequality violada
    """
    
    
    # Extraer aristas del ciclo en el grafo original
    cycle_edges = []
    Q = []  # Aristas que cruzan entre copias (subset impar)
    
    for i in range(len(path) - 1):
        u_node, u_copy = path[i]
        v_node, v_copy = path[i + 1]
        
        # Crear arista en el grafo original
        edge = tuple(sorted([u_node, v_node]))
        
        if edge not in cycle_edges:
            cycle_edges.append(edge)
            
            # Si cambia de copia, esta arista está en Q
            if u_copy != v_copy:
                Q.append(edge)
    
    if len(cycle_edges) == 0:
        return None
    elif len(Q) % 2 == 0:
        return None
    else:
        # Por ahora, retornamos una tupla (Q, cycle_edges) y construimos la expresión fuera
        return (Q, cycle_edges)





def my_callback(model, where):
    model._num_separation_calls = model._num_separation_calls +1
    iteration = model._num_separation_calls

    # Agresivo al inicio, conservador después
    if iteration < 10:
        max_cuts = 50 
    elif iteration < 50:
        max_cuts = 20  
    else:
        max_cuts = 5   
                          

    if where == GRB.Callback.MIPSOL:
        x_vals_dict = {e: model.cbGetSolution(model._x[e]) for e in model._x}

        violations = barahona_mahjoub_separation(model._H, x_vals_dict, max_cuts)
        
        if violations:
            for (Q, C) in violations:
                model._num_cuts_added = model._num_cuts_added + 1
                # Construir expresión Gurobi
                expr = gp.quicksum(model._x[e] for e in Q) - \
                       gp.quicksum(model._x[e] for e in C if e not in Q)
                model.cbLazy(expr <= len(Q) - 1)
    
    elif where == GRB.Callback.MIPNODE:
        status = model.cbGet(GRB.Callback.MIPNODE_STATUS)
        if status == GRB.OPTIMAL:
            x_vals_dict = {e: model.cbGetNodeRel(model._x[e]) for e in model._x}
            violations = barahona_mahjoub_separation(model._H, x_vals_dict, max_cuts)
            
            if violations:
                for (Q, C) in violations:
                    model._num_cuts_added = model._num_cuts_added + 1
                    # print('xx')
                    expr = gp.quicksum(model._x[e] for e in Q) - \
                            gp.quicksum(model._x[e] for e in C if e not in Q)
                    model.cbCut(expr <= len(Q) - 1)
    




def solve_edge_formulation(G, h):
    
    H = build_new_graph(G, h)

    model = gp.Model("Ising_Edge_Formulation")
    model.setParam('OutputFlag', 0)
    model.setParam('TimeLimit', 300)
    model.Params.LazyConstraints = 1
    
    # Edge indicator variables: x[edge] = 1 if edge in cut
    x = model.addVars(H.edges, vtype=GRB.BINARY, name="x")
    
    # Objective
    obj =  gp.quicksum(H.edges[e]['weight'] * x[e] for e in H.edges) 
    model.setObjective(obj, GRB.MAXIMIZE)

    # Estadísticas
    num_cuts_added = 0
    num_separation_calls = 0

    # Variables para las lazy constraints
    #-------------------------------------------------------------------------
    model._x = x
    model._H = H
    model._num_cuts_added = num_cuts_added
    model._num_separation_calls = num_separation_calls
    #-------------------------------------------------------------------------
    
    
    model.optimize(my_callback)
    
        
    total_J = sum(data['weight'] for u, v, data in G.edges(data=True))

    # suma_nodos = sum(H.edges[e]['weight'] for e in H.edges() if H.edges[e]['label'] == 'normal')
    hn = h* G.number_of_nodes()
    
    energy = -2*model.objVal - total_J - hn
    

    return energy, model.objVal, model.Runtime, model._num_cuts_added, model._num_separation_calls



def generate_ising_input(graph_type='grid', size=5, weight_type='ferro', h=0.0, seed=None):
    """
    Genera un grafo G con pesos en las aristas y un campo externo h para el modelo de Ising.
    
    Parámetros:
    - graph_type: Tipo de grafo ('grid' para 2D lattice, 'hexagonal' para hexagonal,
                  'complete' para completo, 'er' para Erdős–Rényi, 'path' para cadena 1D).
    - size: Tamaño aproximado (e.g., n para path/complete/er, side para grid/hexagonal).
    - weight_type: Tipo de pesos ('ferro' para +1, 'antiferro' para -1,
                   'binary_random' para ±1 aleatorio, 'gaussian' para N(0,1) normalizado).
    - h: Campo magnético externo (float).
    - seed: Semilla para reproducibilidad (opcional).
    
    Retorna: (G, h) donde G es un NetworkX Graph con 'weight' en aristas.
    """
    if seed is not None:
        random.seed(seed)
        np.random.seed(seed)
    
    # Generar grafo base
    if graph_type == 'grid':
        G = nx.grid_2d_graph(size, size)
    elif graph_type == 'hexagonal':
        G = nx.hexagonal_lattice_graph(size, size)
    elif graph_type == 'complete':
        G = nx.complete_graph(size)
    elif graph_type == 'er':
        G = nx.erdos_renyi_graph(size, 0.3)  # p=0.3 ajustable
    elif graph_type == 'path':
        G = nx.path_graph(size)
    else:
        raise ValueError("graph_type no soportado.")
    
    # Calcular normalización (para gaussian: sqrt(grado promedio))
    n = G.number_of_nodes()
    if n == 0:
        return G, h
    avg_degree = sum(d for _, d in G.degree()) / n
    norm = np.sqrt(avg_degree) if avg_degree > 0 else 1.0
    
    # Asignar pesos
    for u, v in G.edges():
        if weight_type == 'ferro':
            weight = 1.0
        elif weight_type == 'antiferro':
            weight = -1.0
        elif weight_type == 'binary_random':
            weight = random.choice([-1.0, 1.0])
        elif weight_type == 'gaussian':
            weight = np.random.normal(0, 1) / norm
        else:
            raise ValueError("weight_type no soportado.")
        G[u][v]['weight'] = weight
    
    return G, h


def main():
    G, h = generate_ising_input(graph_type='complete', size=6, weight_type='gaussian', h=0, seed=None)
    spins_nodes, energy_nodes, obj_nodes, runtime_nodes = solve_node_formulation(G, h)
    energy_edges, obj_edges, runtime_edges, restricciones, iteracciones = solve_edge_formulation(G, h)

    print('==============================')
    print("Formulación nodos")
    print("runtime: " + str(runtime_nodes))
    print("objetivo: " + str(obj_nodes))
    print("Energía: " + str(energy_nodes))
    print("spins: " + str(spins_nodes))
    print('------------------------------')
    print("Formulación aristas")
    print("runtime: " + str(runtime_edges))
    print("objetivo: " + str(obj_edges))
    print("Energía: " + str(energy_edges))
    print("Restricciones: " + str(restricciones))
    print('iteracciones: ' + str(iteracciones))
    
    
    # for i in range(100):
    #     G, h = generate_ising_input(graph_type='complete', size=6, weight_type='gaussian', h=0.2, seed=None)
    #     spins_nodes, energy_nodes, obj_nodes, runtime_nodes = solve_node_formulation(G, h)
    #     energy_edges, obj_edges, runtime_edges, restricciones, iteracciones = solve_edge_formulation(G, h)
    #     import math
    #     if not math.isclose(energy_nodes, energy_edges):
    #         print('Error,')
    #         print("Energía 1: " + str(energy_nodes))
    #         print("Energía 2: " + str(energy_edges))


if __name__ == "__main__":
    main()

