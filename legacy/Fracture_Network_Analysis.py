import fracpaq as fpq 
import networkx as nx
import numpy as np
import math
from typing import Tuple, List, Dict
import matplotlib.pyplot as plt

# def create_fracture_network(nodexlist: List[List[float]], 
#                           nodeylist: List[List[float]]) -> nx.DiGraph:
#     """
#     Convert fracture data into a network structure.
    
#     Parameters:
#     nodexlist: List of lists, where each inner list contains x-coordinates of nodes for one fracture
#     nodeylist: List of lists, where each inner list contains y-coordinates of nodes for one fracture
    
#     Returns:
#     G: NetworkX directed graph where:
#         - Nodes represent fracture intersections and endpoints
#         - Edges represent fracture segments
#         - Edge attributes include length, orientation, and capacity
#     """
#     G = nx.DiGraph()
    
#     # First, add all nodes from the fracture traces
#     node_counter = 0
#     node_mapping = {}  # Maps (x,y) coordinates to node IDs
    
#     # Add nodes for all points
#     for frac_idx in range(len(nodexlist)):
#         for point_idx in range(len(nodexlist[frac_idx])):
#             x = nodexlist[frac_idx][point_idx]
#             y = nodeylist[frac_idx][point_idx]
#             point = (round(x, 6), round(y, 6))  # Round to avoid floating point issues
            
#             if point not in node_mapping:
#                 node_id = f"n{node_counter}"
#                 node_mapping[point] = node_id
#                 # Store coordinates as separate attributes
#                 G.add_node(node_id, 
#                           x_coord=x, 
#                           y_coord=y)
#                 node_counter += 1
    
#     # Add edges (fracture segments)
#     edge_counter = 0
#     for frac_idx in range(len(nodexlist)):
#         for point_idx in range(len(nodexlist[frac_idx]) - 1):
#             # Get current and next point
#             x1 = nodexlist[frac_idx][point_idx]
#             y1 = nodeylist[frac_idx][point_idx]
#             x2 = nodexlist[frac_idx][point_idx + 1]
#             y2 = nodeylist[frac_idx][point_idx + 1]
            
#             # Get node IDs
#             node1 = node_mapping[(round(x1, 6), round(y1, 6))]
#             node2 = node_mapping[(round(x2, 6), round(y2, 6))]
            
#             # Calculate segment properties
#             length = np.sqrt((x2-x1)**2 + (y2-y1)**2)
#             angle = np.degrees(np.arctan2(y2-y1, x2-x1))
#             if angle < 0:
#                 angle += 360
                
#             # Add edges in both directions
#             edge_attrs = {
#                 'length': length,
#                 'orientation': angle,
#                 'capacity': length,  # Initial capacity based on length
#                 'id': edge_counter
#             }
            
#             G.add_edge(node1, node2, **edge_attrs)
#             edge_counter += 1
            
#             # Add reverse edge with same properties but different ID
#             edge_attrs['id'] = edge_counter
#             G.add_edge(node2, node1, **edge_attrs)
#             edge_counter += 1
    
#     return G


def create_fracture_network(frac_set_x, frac_set_y, threshold_multiplier=1.0):
    G = nx.Graph()
    for i in range(len(frac_set_x)):
        for j in range(len(frac_set_x[i]) - 1):
            p1 = (frac_set_x[i][j], frac_set_y[i][j])
            p2 = (frac_set_x[i][j + 1], frac_set_y[i][j + 1])

            # Calculate length
            dx = p2[0] - p1[0]
            dy = p2[1] - p1[1]
            length = np.sqrt(dx**2 + dy**2)

            # Calculate orientation
            orientation = math.degrees(math.atan2(dy, dx))

             # Create nodes and edges, ensuring coordinates are stored
            if not G.has_node(p1):
                G.add_node(p1, x=p1[0], y=p1[1])  # Store coordinates for the node
            if not G.has_node(p2):
                G.add_node(p2, x=p2[0], y=p2[1])  # Store coordinates for the node
            
            G.add_edge(p1, p2, capacity=1, orientation=orientation, length=length)

    # Connect nearby endpoints
    endpoints = []
    distances = [] #for threshold calculation
    for i in range(len(frac_set_x)):
        endpoints.append((frac_set_x[i][0], frac_set_y[i][0]))
        endpoints.append((frac_set_x[i][-1], frac_set_y[i][-1]))
    
    # Calculate threshold dynamically
    for i in range(len(endpoints)):
        for j in range(i + 1, len(endpoints)):
            dist = np.sqrt((endpoints[i][0] - endpoints[j][0])**2 + (endpoints[i][1] - endpoints[j][1])**2)
            distances.append(dist)

    if distances:
      threshold = np.percentile(distances, 95) * threshold_multiplier  # Use 95th percentile as a starting point
    else:
      threshold=1e-5 #or any other default value
    print(f"Using threshold: {threshold}")


    for i in range(len(endpoints)):
        for j in range(i + 1, len(endpoints)):
            dx = endpoints[j][0] - endpoints[i][0]
            dy = endpoints[j][1] - endpoints[i][1]
            dist = np.sqrt(dx**2 + dy**2)
            if dist <= threshold:
                # Calculate length
                length = dist
                # Calculate orientation
                orientation = math.degrees(math.atan2(dy, dx))

                # Create nodes and edges, ensuring coordinates are stored
                if not G.has_node(endpoints[i]):
                    G.add_node(endpoints[i], x=endpoints[i][0], y=endpoints[i][1])

                if not G.has_node(endpoints[j]):
                    G.add_node(endpoints[j], x=endpoints[j][0], y=endpoints[j][1])

                G.add_edge(endpoints[i], endpoints[j], capacity=1, orientation=orientation, length=length)


    return G

def calculate_stress_distribution(G: nx.DiGraph, 
                                stress_direction: float,
                                verbose: bool = True) -> Dict:
    """
    Calculate stress flow through the network.
    
    Parameters:
    G: NetworkX directed graph representing the fracture network
    stress_direction: Angle of applied stress in degrees
    verbose: Whether to print diagnostic information
    
    Returns:
    Dictionary containing flow values and stress concentration points
    """
    # Update edge capacities based on orientation relative to stress
    for u, v, data in G.edges(data=True):
        angle_difference = abs(data['orientation'] - stress_direction)
        if angle_difference > 180:
            angle_difference = 360 - angle_difference
        
        # Capacity is higher for fractures aligned with stress direction
        alignment_factor = np.cos(np.radians(angle_difference))
        # Ensure positive non-zero capacity
        data['capacity'] = max(0.1, data['length'] * (0.5 + 0.5 * abs(alignment_factor)))
        
        if 'id' not in data:
            data['id'] = -3  # Default ID for edges without one
    
    # Find potential source and sink nodes
    x_coords = nx.get_node_attributes(G, 'x')  # Get x-coordinates
    y_coords = nx.get_node_attributes(G, 'y')  # Get y-coordinates


    if not x_coords: # Handle the empty coordinates case
      x_coords = {node:node[0] for node in G.nodes}
      y_coords = {node:node[1] for node in G.nodes}
      nx.set_node_attributes(G, x_coords, "x")
      nx.set_node_attributes(G, y_coords, "y")

    min_x = min(x_coords.values())
    max_x = max(x_coords.values())
    min_y = min(y_coords.values())
    max_y = max(y_coords.values())
    
    # for u, v, data in G.edges(data=True):
    #     print(f"Edge ({u}, {v}): Capacity = {data['capacity']:.2f}, Length = {data['length']:.2f}, Orientation = {data['orientation']:.2f}")

    # Use more generous threshold for source/sink selection
    threshold = 0.15 * (max_y - min_y)
    sources = [n for n, y in y_coords.items() if abs(y - min_y) < threshold]
    sinks = [n for n, y in y_coords.items() if abs(y - max_y) < threshold]
    
    if verbose:
        print(f"Y-coordinate range: {min_y:.2f} to {max_y:.2f}")
        print(f"Using threshold: {threshold:.2f}")
        print(f"Found {len(sources)} source nodes and {len(sinks)} sink nodes")
    
    # Add super source and super sink with scaled coordinates
    G.add_node('super_source', x_coord=0, y_coord=min_y-threshold)
    G.add_node('super_sink', x_coord=0, y_coord=max_y+threshold)
    
    # Connect super source and sink with high capacity
    # Get statistics about edge capacities
    capacities = [data['capacity'] for _, _, data in G.edges(data=True)]
    max_capacity = max(capacities)
    avg_capacity = np.mean(capacities)
    
    # Set connection capacity to be significantly higher than existing capacities
    connection_capacity = max(1000, max_capacity * 100)  # Ensure connections aren't limiting
    
    if verbose:
        print(f"\nCapacity statistics:")
        print(f"Edge capacities - Min: {min(capacities):.2f}, Max: {max_capacity:.2f}, Mean: {avg_capacity:.2f}")
        print(f"Super source/sink connection capacity: {connection_capacity:.2f}")
    
    for source in sources:
        G.add_edge('super_source', source, capacity=connection_capacity, id=-1)
    for sink in sinks:
        G.add_edge(sink, 'super_sink', capacity=connection_capacity, id=-2)
    
    try:
        # Try different flow algorithms and use the one that gives best results
        if verbose:
            print("\nTrying different flow algorithms:")
        
        # Try Edmonds-Karp algorithm
        try:
            max_flow_ek, flow_dict_ek = nx.maximum_flow(G, 'super_source', 'super_sink', 
                                                       flow_func=nx.algorithms.flow.edmonds_karp)
            if verbose:
                print(f"Edmonds-Karp algorithm flow: {max_flow_ek:.2f}")
        except Exception as e:
            if verbose:
                print(f"Edmonds-Karp algorithm failed: {str(e)}")
            max_flow_ek = 0
            flow_dict_ek = {}
            
        # Try Preflow-Push algorithm
        try:
            max_flow_pp, flow_dict_pp = nx.maximum_flow(G, 'super_source', 'super_sink',
                                                       flow_func=nx.algorithms.flow.preflow_push)
            if verbose:
                print(f"Preflow-Push algorithm flow: {max_flow_pp:.2f}")
        except Exception as e:
            if verbose:
                print(f"Preflow-Push algorithm failed: {str(e)}")
            max_flow_pp = 0
            flow_dict_pp = {}
            
        # Use the best result
        if max_flow_ek >= max_flow_pp:
            max_flow_value = max_flow_ek
            flow_dict = flow_dict_ek
        else:
            max_flow_value = max_flow_pp
            flow_dict = flow_dict_pp
            
        if verbose:
            print(f"Selected maximum flow value: {max_flow_value:.2f}")
        
        if verbose:
            print(f"\nFlow calculation details:")
            print(f"Maximum flow value: {max_flow_value:.2f}")
            print(f"Number of nodes with non-zero flow: {sum(1 for f in flow_dict.values() if sum(f.values()) > 0)}")
        
        # Identify stress concentration points with lower threshold
        stress_concentrations = []
        flow_threshold = 0.5 * max_flow_value  # Lower threshold to 50%
        
        for node in G.nodes():
            if node not in ['super_source', 'super_sink']:
                # Calculate total flow through this node
                total_flow = sum(flow_dict[node].values()) if node in flow_dict else 0
                if total_flow > flow_threshold:
                    stress_concentrations.append({
                        'node': node,
                        'flow': total_flow,
                        'coordinates': (G.nodes[node]['x_coord'], 
                                      G.nodes[node]['y_coord'])
                    })
        
        return {
            'max_flow': max_flow_value,
            'flow_distribution': flow_dict,
            'stress_concentrations': stress_concentrations
        }
        
    finally:
        # Clean up by removing super source/sink
        G.remove_node('super_source')
        G.remove_node('super_sink')
    
     


def analyze_fracture_network(nodexlist: List[List[float]], 
                           nodeylist: List[List[float]], 
                           stress_direction: float = 0,
                           verbose = False, threshold_multiplier=1.0) -> Tuple[nx.DiGraph, Dict]:
    """
    Main function to analyze fracture network.
    
    Parameters:
    nodexlist: List of lists of x-coordinates from getNodes
    nodeylist: List of lists of y-coordinates from getNodes
    stress_direction: Angle of applied stress in degrees
    verbose: Whether to print diagnostic information
    
    Returns:
    G: NetworkX directed graph representing the fracture network
    results: Dictionary containing analysis results
    """
    # Create network
    G = create_fracture_network(nodexlist, nodeylist, threshold_multiplier)
    
    if verbose:
        print("\nNetwork statistics:")
        print(f"Number of nodes: {len(G.nodes())}")
        print(f"Number of edges: {len(G.edges())}")
        
        # Calculate some basic network metrics
        degrees = [d for _, d in G.degree()]
        print(f"Average node degree: {np.mean(degrees):.2f}")
        print(f"Maximum node degree: {max(degrees)}")

    # Calculate stress distribution
    results = calculate_stress_distribution(G, stress_direction, verbose)
    
    #Network Visualization for Debugging #ADDED FOR DEBUGGING
    nx.draw(G, with_labels=False, node_size=10)
    plt.title("Fracture Network")
    plt.show()

    #Saving network to gexf file for visualization #ADDED FOR DEBUGGING

    nx.write_gexf(G, "fracture_network_debug.gexf")
    
    return G, results

if __name__ == "__main__":
    # Read your data
    NodeList = fpq.getNodes('Tullo1.txt')
    nodexlist, nodeylist = NodeList

    # Analyze the network
    G, results = analyze_fracture_network(nodexlist, nodeylist, stress_direction=0)

    # Print results
    print("\nAnalysis results:")
    print(f"Maximum stress flow: {results['max_flow']:.2f}")
    print("\nStress concentration points:")
    for point in results['stress_concentrations']:
        print(f"At coordinates {point['coordinates']}: flow = {point['flow']:.2f}")