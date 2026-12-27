# generates sample spatial networks and habitat data in .CSV files for testing
import shutil
from copy import deepcopy

import numpy as np
import os
import networkx  # https://networkx.org/documentation/stable/reference/generators.html
import random
from source_code.cluster_functions import cluster_next_element

# ----------------------------- FOLDER PREPARATION ----------------------- #

def save_array(file, print_array):
    with open(file, mode='w') as f:
        np.savetxt(f, print_array, delimiter=', ', newline='\n', fmt='%.20f')


def check_and_create_directory(test_set, dir_path, can_overwrite_existing_dataset):
    if os.path.exists(dir_path):
        if not can_overwrite_existing_dataset:
            raise Exception("This spatial dataset already exists.")
        else:
            # overwrite: delete the existing directory then re-create a fresh empty directory
            print(f"Test set {test_set} already existed - deleting previous files and clearing directory.")
            shutil.rmtree(dir_path)
            os.makedirs(dir_path)
    else:
        os.makedirs(dir_path)


def create_description_file(desc, dir_path):
    with open(file=f'{dir_path}/description.txt', mode='w') as f:
        f.write(desc)


# ----------------------------- CONSTRUCTING THE SPATIAL NETWORK ----------------------- #

# THIS HAPPENS FIRST, AS OTHER PROPERTIES MAY DEPEND ON POSITION (AND THEN ADJACENCY)
def generate_patch_position(num_patches, graph_para,
                            generated_habitat_probabilities, generated_habitat_set):
    # Automatically place them in a rectangular grid
    num_rows = int(np.ceil(np.sqrt(num_patches)))
    num_columns = int(np.ceil(num_patches / num_rows))
    position_array = np.zeros([num_patches, 2])
    clique_membership = np.zeros([num_patches, 3])  # [patch num., [clique num., clique size, habitat type (optional)]]
    actual_habitat_list = list(generated_habitat_set)

    # Layout of positions
    #
    if graph_para["GRAPH_LAYOUT"] == "cliquey_network" or graph_para["GRAPH_TYPE"] == "cliquey_network":
        # clustered cliquey network inspired by Cui and O'Hare
        clique_para = graph_para["CLIQUE_PARA"]
        clique_specification = clique_para["CLIQUE_SPECIFICATION"]
        # this should be a dictionary of sizes and relative frequencies
        # check:
        total_freq = 0.0
        normalisation_factor = 0.0
        for clique_size in clique_specification.keys():
            total_freq += clique_specification[clique_size]
            normalisation_factor += clique_size * clique_specification[clique_size]
        if np.abs(total_freq - 1.0) > 1e6:
            raise ValueError("Total frequency is not equal to 1.0.")

        clique_size_list = []
        patches_assigned = 0
        for clique_size in clique_specification.keys():
            num_cliques = int(num_patches * clique_specification[clique_size] / normalisation_factor)
            clique_size_list.extend([clique_size for _ in range(num_cliques)])
            patches_assigned += num_cliques * clique_size
        # add leftovers
        if patches_assigned < num_patches:
            clique_size_list.append(num_patches - patches_assigned)

        # assign the patches
        running_total = 0
        for clique_index, clique_size in enumerate(clique_size_list):
            clique_membership[running_total:running_total+clique_size, 0:2] = [clique_index, clique_size]
            running_total += clique_size

        # drawing
        num_cliques = len(clique_size_list)
        big_theta_increment = 1 / num_cliques * 2.0 * np.pi

        patch_size = graph_para["SIZE_PARA"]["MAX_VALUE"]
        big_radius = 6 * patch_size * np.max(clique_size_list) / (np.pi * big_theta_increment)
        # this should be enough to visibly separate the cliques regardless of number of patches and cliques

        for patch in range(num_patches):
            centre_x = big_radius * np.cos(big_theta_increment * clique_membership[patch, 0])
            centre_y = big_radius * np.sin(big_theta_increment * clique_membership[patch, 0])
            little_theta_increment = 2.0 * np.pi / clique_membership[patch, 1]
            little_radius = max(3, 3.0 * patch_size / little_theta_increment)  # so each arc is 3x patch radius
            x = centre_x + little_radius * np.cos(little_theta_increment * patch)
            y = centre_y + little_radius * np.sin(little_theta_increment * patch)
            position_array[patch, 0] = x
            position_array[patch, 1] = y

        # Now, check if we need to determine habitat types early based on clique, for use with determining adjacency
        # out of the usual sequence (position > adjacency > habitat):
        if clique_para["ADJACENCY_TYPE"] == "habitat_based":
            if clique_para["CLIQUE_HABITATS"] is not None:

                # if clique sizes could not be exactly assigned, there will be some overflow - with an additional
                # clique of potentially unknown size. So we will need to account for that and set to nearest value.

                for patch_num in range(num_patches):
                    actual_size = int(clique_membership[patch_num, 1])
                    if actual_size in clique_para["CLIQUE_HABITATS"]:
                        clique_membership[patch_num, 2] = clique_para["CLIQUE_HABITATS"][actual_size]
                    else:
                        # find the nearest clique size
                        best_delta = float('inf')
                        list_of_closest = []
                        for possible_size in clique_para["CLIQUE_HABITATS"]:
                            size_delta = np.abs(possible_size - actual_size)
                            if size_delta < best_delta:
                                best_delta = size_delta
                                list_of_closest = [possible_size]
                            elif possible_size == actual_size:
                                list_of_closest.append(possible_size)
                        # then choose one (of the possibly two - if equally distant above and below)
                        indexed_size = random.choice(list_of_closest)
                        clique_membership[patch_num, 2] = clique_para["CLIQUE_HABITATS"][indexed_size]

            else:
                clique_membership[:, 2] = generate_habitat_by_clique_not_size(
                    clique_membership=clique_membership,
                    num_patches=num_patches,
                    generated_habitat_probabilities=generated_habitat_probabilities,
                    actual_habitat_list=actual_habitat_list
                )

    # Apart from drawing the clusters for a cliquey network, the default is grid
    elif graph_para["GRAPH_LAYOUT"] == "grid":
        for patch in range(num_patches):
            x = np.mod(patch, num_columns)
            y = np.floor(patch / num_columns)
            position_array[patch, 0] = x
            position_array[patch, 1] = y
    elif graph_para["GRAPH_LAYOUT"] == "ring":
        theta_increment = 2.0 * np.pi / num_patches
        scale_factor = 0.75  # if typical patch size (radius) is 1, set this >0.5 to separate patches in clique
        radius = max(2, scale_factor / np.sin(theta_increment / 2))
        for patch in range(num_patches):
            position_array[patch, 0] = radius * np.cos(theta_increment * patch)
            position_array[patch, 1] = radius * np.sin(theta_increment * patch)
    elif graph_para["GRAPH_LAYOUT"] == "star":
        if num_patches > 1:
            theta_increment = 2.0 * np.pi / (num_patches - 1)
            scale_factor = 0.75  # if typical patch size (radius) is 1, set this >0.5 to separate patches in clique
            radius = max(2, scale_factor / np.sin(theta_increment / 2))
            # patch 0 (the centre of the star) is at [0,0] by default. Assign (r,theta) for the remaining n-1 patches:
            for patch in range(1, num_patches):
                position_array[patch, 0] = radius * np.cos(theta_increment * (patch-1))
                position_array[patch, 1] = radius * np.sin(theta_increment * (patch-1))
    elif graph_para["GRAPH_LAYOUT"] == "space_filling_curve":
        # set in a curving pattern that becomes more and more spaced out
        x = -1
        y = 0
        x_direction = 1
        for patch in range(num_patches):
            x += x_direction * (1.0 + 0.05*patch)
            y += 0.005*patch
            if x >= num_columns or x <= -1:
                x_direction *= -1
                x += x_direction
                y += 2
            position_array[patch, 0] = x
            position_array[patch, 1] = y
    elif graph_para["GRAPH_LAYOUT"] == "tree":
        # a full tree. Hard to see if too many patches
        x = 0
        y = 0
        y_direction = 1
        for patch in range(num_patches):
            y_direction *= -1
            x += 0.5
            y += (1 + 0.1*patch)**3.0 * y_direction
            position_array[patch, 0] = x
            position_array[patch, 1] = y
    elif graph_para["GRAPH_LAYOUT"] == "spiral":
        # a full tree. Hard to see if too many patches
        radius = 0.0
        theta = 0.0
        for patch in range(num_patches):
            radius += (0.1 + 1 / (1 + 0.5 * patch))
            theta += (0.1 + 0.2 / (1 + 0.1 * patch))
            position_array[patch, 0] = radius*np.cos(theta)
            position_array[patch, 1] = radius*np.sin(theta)
    elif graph_para["GRAPH_LAYOUT"] == "rgg":
        # draw position uniformly from [0, 1]^2
        for patch in range(num_patches):
            position_array[patch, 0] = np.random.uniform(low=0.0, high=1.0)
            position_array[patch, 1] = np.random.uniform(low=0.0, high=1.0)
    else:
        raise Exception("What is the GRAPH_LAYOUT of the spatial network?")

    return position_array, clique_membership

def generate_habitat_by_clique_not_size(clique_membership, num_patches,
                                        generated_habitat_probabilities, actual_habitat_list):
    # habitats uniform by clique, but not related to clique size
    output_habitat_array = np.zeros([num_patches])
    actual_num_habitats = len(actual_habitat_list)
    for clique in range(int(max(clique_membership[:, 0])) + 1):
        # decide the habitat type for that clique
        if generated_habitat_probabilities is not None:  # Option 2.
            # according to the habitat probabilities, redrawn for each clique
            clique_habitat = actual_habitat_list[np.random.choice(actual_num_habitats,
                                                                  p=np.transpose(generated_habitat_probabilities)[0])]
        else:  # Option 3.
            clique_habitat = actual_habitat_list[np.random.choice(actual_num_habitats)]
        # then iterate over patches and assign that chosen habitat if they are a member of the current clique
        for _ in range(num_patches):
            if clique_membership[_, 0] == clique:
                output_habitat_array[_] = clique_habitat
    return output_habitat_array

def generate_patch_adjacency(num_patches, graph_para, position_array, clique_membership):
    # Now adjacency
    num_rows = int(np.ceil(np.sqrt(num_patches)))
    num_columns = int(np.ceil(num_patches / num_rows))
    graph_type = graph_para["GRAPH_TYPE"]
    adjacency_array = np.zeros([num_patches, num_patches])
    adjacency_spec = graph_para["ADJACENCY_MANUAL_SPEC"]
    if graph_type == "manual":
        # the "ADJACENCY_MANUAL_SPEC" should be a list (length = num_patches) of lists (length = num_patches)
        if adjacency_spec is not None and type(adjacency_spec) == list and len(adjacency_spec) == num_patches:
            # check dimensions and values and that the result is a symmetric matrix
            for x in range(num_patches):
                if type(adjacency_spec[x]) == list and len(adjacency_spec[x]) == num_patches:
                    for y in range(num_patches):
                        if adjacency_spec[x][y] not in [0, 1]:
                            raise Exception("Error in graph_para['ADJACENCY_MANUAL_SPEC']. "
                                            "Values should only be '0' or '1'.")
                        if adjacency_spec[x][y] != adjacency_spec[y][x]:
                            raise Exception("Error in graph_para['ADJACENCY_MANUAL_SPEC']. Matrix is not symmetric.")
                else:
                    raise Exception(f"Error in graph_para['ADJACENCY_MANUAL_SPEC']. Row {x} is not a list with "
                                    f"the correct number of columns.")
                if adjacency_spec[x][x] != 1:
                    raise Exception("Error in graph_para['ADJACENCY_MANUAL_SPEC']. Diagonals should all be 1 unless the"
                                    " patch is removed.")
            # convert list of lists from the parameters to an array
            adjacency_array = np.asarray(adjacency_spec)
        else:
            raise Exception("Error in graph_para['ADJACENCY_MANUAL_SPEC']. Incorrect number of rows.")
    else:
        # check that user was not attempting to manually specify adjacency and forgot to set the graph type
        if adjacency_spec is not None and type(adjacency_spec) == list and len(adjacency_spec) != 0:
            raise Exception("Check that graph type is `manual' or clear the manual adjacency specification.")

        if graph_type == "lattice":
            for x in range(num_patches):
                for y in range(num_patches):
                    is_suitable = False

                    # include diagonals?
                    if graph_para["IS_LATTICE_INCLUDE_DIAGONALS"]:
                        test_distance = 1.999
                    else:
                        test_distance = 1.001
                    # check regular within-grid adjacency
                    if np.linalg.norm(np.array([position_array[x, 0] - position_array[y, 0],
                                                position_array[x, 1] - position_array[y, 1]])) < test_distance:
                        is_suitable = True

                    # wrap around?
                    if graph_para["IS_LATTICE_WRAPPED"]:
                        # we need to check the minimum distance across all the types of edges of the lattice
                        # to ensure we catch all cases (esp. when diagonals are possible), we go look at both patches
                        # and determine if we will need to check their 'modulated/wrapped' x and y values.
                        if position_array[x, 0] == num_columns - 1:
                            patch_x_x_possible = [position_array[x, 0], -1]
                        else:
                            patch_x_x_possible = [position_array[x, 0]]
                        if position_array[y, 0] == num_columns - 1:
                            patch_y_x_possible = [position_array[y, 0], -1]
                        else:
                            patch_y_x_possible = [position_array[y, 0]]

                        if position_array[x, 1] == num_rows - 1:
                            patch_x_y_possible = [position_array[x, 1], -1]
                        else:
                            patch_x_y_possible = [position_array[x, 1]]
                        if position_array[y, 1] == num_rows - 1:
                            patch_y_y_possible = [position_array[y, 1], -1]
                        else:
                            patch_y_y_possible = [position_array[y, 1]]
                        # then we look at all combinations to determine if there is a shortcut
                        min_x_dist = num_columns
                        for patch_x_x in patch_x_x_possible:
                            for patch_y_x in patch_y_x_possible:
                                min_x_dist = min(min_x_dist, np.abs(patch_x_x - patch_y_x))
                        min_y_dist = num_rows
                        for patch_x_y in patch_x_y_possible:
                            for patch_y_y in patch_y_y_possible:
                                min_y_dist = min(min_y_dist, np.abs(patch_x_y - patch_y_y))
                        if np.linalg.norm(np.array([min_x_dist, min_y_dist])) < test_distance:
                            is_suitable = True

                    if is_suitable:
                        draw = np.random.binomial(n=1, p=graph_para["LATTICE_GRAPH_CONNECTIVITY"])
                        adjacency_array[x, y] = draw
                        adjacency_array[y, x] = draw
        elif graph_type in ["line", "ring"]:
            for x in range(num_patches):
                if x > 0:
                    adjacency_array[x - 1, x] = 1
                if x < num_patches - 1:
                    adjacency_array[x, x + 1] = 1
            if graph_type == "ring":
                # then connect the ends
                adjacency_array[0, num_patches-1] = 1
                adjacency_array[num_patches-1, 0] = 1
        elif graph_type == "star":
            # all patches only adjacent to the first patch
            for x in range(num_patches):
                adjacency_array[x, 0] = 1
                adjacency_array[0, x] = 1
        elif graph_type == "random":
            for x in range(num_patches):
                for y in range(x):
                    draw = np.random.binomial(n=1, p=graph_para["RANDOM_GRAPH_CONNECTIVITY"])
                    adjacency_array[x, y] = draw
                    adjacency_array[y, x] = draw
        elif graph_type == "small_world":
            # https://networkx.org/documentation/stable/reference/generated/
            # networkx.generators.random_graphs.watts_strogatz_graph.html
            graph = networkx.watts_strogatz_graph(n=num_patches,
                                                  k=graph_para["SMALL_WORLD_NUM_NEIGHBOURS"],
                                                  p=graph_para["SMALL_WORLD_SHORTCUT_PROBABILITY"])
            adjacency_array = networkx.to_numpy_array(graph)
            if len(graph.nodes) == 0:
                raise Exception("Small World graph failed to generate - probably unsuitable number "
                                "of neighbours for this number of patches.")

        elif graph_type == "scale_free":
            # https://networkx.org/documentation/stable/reference/generated/
            # networkx.generators.directed.scale_free_graph.html
            graph = networkx.scale_free_graph(n=num_patches)  # directed
            adjacency_array = networkx.to_numpy_array(networkx.to_undirected(graph))
            adjacency_array[adjacency_array > 1] = 1
        elif graph_type == "cluster":
            # https://networkx.org/documentation/stable/reference/generated/
            # networkx.generators.random_graphs.powerlaw_cluster_graph.html
            graph = networkx.powerlaw_cluster_graph(n=num_patches,
                                                    m=graph_para["CLUSTER_NUM_NEIGHBOURS"],
                                                    p=graph_para["CLUSTER_PROBABILITY"], )
            adjacency_array = networkx.to_numpy_array(graph)
        elif graph_type == "erdos_renyi_random":
            # https://networkx.org/documentation/stable/reference/generated/
            # networkx.generators.random_graphs.erdos_renyi_graph.html
            graph = networkx.erdos_renyi_graph(n=num_patches, p=graph_para["RANDOM_GRAPH_CONNECTIVITY"])
            adjacency_array = networkx.to_numpy_array(graph)
        elif graph_type == "balanced_tree":
            # https://networkx.org/documentation/stable/reference/generated/
            # networkx.generators.classic.balanced_tree.html
            test_num_nodes = 0
            possible_height = 0
            test_difference = 0
            for possible_height in range(num_patches):
                test_num_nodes += graph_para["TREE_BRANCHING"]**possible_height
                test_difference = test_num_nodes - num_patches
                if test_difference >= 0:
                    break
            tree_height = possible_height
            graph = networkx.balanced_tree(r=graph_para["TREE_BRANCHING"], h=tree_height)
            # now prune back down to desired number of patches
            # these will be from the last graph_para["TREE_BRANCHING"]**possible_height amount added to the nodes
            if test_difference > 0:
                last_nodes_to_remove = list(np.random.choice(graph_para["TREE_BRANCHING"]**possible_height,
                                                             size=test_difference, replace=False))
                graph.remove_nodes_from(list(n for n in graph.nodes if test_num_nodes-n-1 in last_nodes_to_remove))
            adjacency_array = networkx.to_numpy_array(graph)
        elif graph_type == "power_law_tree":
            # https://networkx.org/documentation/stable/reference/generated/
            # networkx.generators.random_graphs.random_powerlaw_tree.html
            graph = networkx.random_powerlaw_tree(n=num_patches, gamma=graph_para["TREE_POWER"], tries=10000)
            adjacency_array = networkx.to_numpy_array(graph)
        elif graph_type == "cliquey_network":
            # clustered cliquey network inspired by Cui and O'Hare
            #
            # there are two possible methods of adjacency assignment:
            if graph_para["CLIQUE_PARA"]["ADJACENCY_TYPE"] == "habitat_based":
                # this method draws links with probabilities dependent upon the habitat types of the patches
                # and can e.g. be used to prevent links between clusters of the same habitat type so that cliques
                # are perfectly segregated by habitat type. It does NOT require the cliques to have uniform habitat!
                #
                #
                # In this option, WITHIN / BETWEEN _CLIQUE_PROBABILITY will be habitat dictionaries of lists.
                for x in range(num_patches):
                    clique_x = clique_membership[x, 0]
                    habitat_x = clique_membership[x, 2]
                    habitat_int_probability_list = graph_para["CLIQUE_PARA"]["WITHIN_CLIQUE_PROBABILITY"][habitat_x]
                    habitat_ext_probability_list = graph_para["CLIQUE_PARA"]["BETWEEN_CLIQUE_PROBABILITY"][habitat_x]
                    for y in range(num_patches):
                        if x == y:
                            adjacency_array[x, y] = 1
                        else:
                            clique_y = clique_membership[y, 0]
                            habitat_y = int(clique_membership[y, 2])
                            if clique_x == clique_y:
                                draw = np.random.binomial(n=1, p=habitat_int_probability_list[habitat_y])
                            else:
                                draw = np.random.binomial(n=1, p=habitat_ext_probability_list[habitat_y])
                            adjacency_array[x, y] = draw

            elif graph_para["CLIQUE_PARA"]["ADJACENCY_TYPE"] == "clique_based":
                # this method pays no mind to the habitat types and simply draws adjacency based on two global values
                # for the probability of connection within and between cliques
                within_clique_probability = graph_para["CLIQUE_PARA"]["WITHIN_CLIQUE_PROBABILITY"]  # will be float
                between_clique_probability = graph_para["CLIQUE_PARA"]["BETWEEN_CLIQUE_PROBABILITY"]  # will be float
                for x in range(num_patches):
                    for y in range(x+1, num_patches):
                        if clique_membership[x, 0] == clique_membership[y, 0]:
                            draw = np.random.binomial(n=1, p=within_clique_probability)
                            adjacency_array[x, y] = draw
                            adjacency_array[y, x] = draw
                        else:
                            draw = np.random.binomial(n=1, p=between_clique_probability)
                            adjacency_array[x, y] = draw
                            adjacency_array[y, x] = draw
            else:
                raise ValueError("Which cliquey-network adjacency method is to be used in the spatial network?")

            # after using either method, check if it is necessary to draw one link between each pair of cliques
            if graph_para["CLIQUE_PARA"]["IS_ENSURE_CLIQUES_CONNECTED"]:
                # if so, we just connect the first pairs of each
                num_cliques = int(max(clique_membership[:, 0])) + 1
                if num_cliques > 1:

                    # iterate over cliques
                    for x in range(num_cliques):

                        # get the list of all the patches in THIS clique
                        x_patch_list = []
                        for x_0 in range(num_patches):
                            if clique_membership[x_0, 0] == x:
                                x_patch_list.append(x_0)

                        # then look at each other clique, what patches are in them
                        for y in range(x+1, num_cliques):
                            y_patch_list = []
                            is_link = False
                            for y_0 in range(num_patches):
                                if clique_membership[y_0, 0] == y:
                                    y_patch_list.append(y_0)
                                    # and check adjacency
                                    for x_0 in x_patch_list:
                                        if adjacency_array[x_0, y_0] == 1:
                                            is_link = True
                                            break
                                if is_link:
                                    break

                            # if no link between cliques x and y, draw one
                            if not is_link:
                                draw_x = np.random.choice(x_patch_list)
                                draw_y = np.random.choice(y_patch_list)
                                adjacency_array[draw_x, draw_y] = 1
                                adjacency_array[draw_y, draw_x] = 1

            # we return clique membership from this function
        elif graph_type == "rgg":
            # requires the positions to have been generated from a uniform distribution already ("GRAPH_LAYOUT" = rgg)
            for x in range(num_patches):
                for y in range(x+1, num_patches):
                    if np.sqrt((position_array[x,0]-position_array[y,0])**2.0 + (
                            position_array[x,1]-position_array[y,1])**2.0) < graph_para["RGG_RADIUS"]:
                        adjacency_array[x, y] = 1
                        adjacency_array[y, x] = 1
        else:
            raise Exception("Which type of graph is the spatial network?")

    # check that adjacency array has correctly generated:
    if adjacency_array.shape[0] != num_patches or adjacency_array.shape[1] != num_patches:
        raise Exception("Graph generation process has failed to produce adjacency array of size NxN "
                        "where N is the number of patches specified.")
    else:
        # ensure every patch is always considered adjacent to itself
        for x in range(num_patches):
            adjacency_array[x, x] = 1

        # ensure that the adjacency graphs are always symmetric
        for x in range(num_patches):
            for y in range(num_patches):
                if adjacency_array[x, y] == 1:
                    adjacency_array[y, x] = 1

    # now we check if there was a minimum requirement for overall connectedness in the sense of a minimum largest
    # cluster / subgraph size in the generated spatial network:
    minimum_cluster_size = graph_para["MINIMUM_CONNECTED_SUBGRAPH_SIZE"]
    if not (type(minimum_cluster_size)==int and 1<= minimum_cluster_size <= num_patches):
        raise Exception("Value of graph_para['MINIMUM_CONNECTED_SUBGRAPH_SIZE'] is not appropriate.")

    elif minimum_cluster_size > 1:

        # partition the network
        cluster_pool = []
        patch_cluster_identifier = np.zeros(num_patches)  # a lookup for "which cluster is this patch in?"
        patch_pool = set(range(num_patches))

        # generate a temporary neighbours list (faster than checking the adjacent array)
        neighbours_list = []
        for patch in range(num_patches):
            this_patch_neighbour_list = []
            for other_patch in range(num_patches):
                if adjacency_array[patch, other_patch] == 1 or adjacency_array[other_patch, patch] == 1:
                    this_patch_neighbour_list.append(other_patch)
            this_patch_neighbour_list.remove(patch)
            neighbours_list.append(this_patch_neighbour_list)

        while len(patch_pool) > 0:
            # while there are unassigned patches, draw one and initialise a new cluster
            draw_patch = random.choice(list(patch_pool))
            patch_pool.remove(draw_patch)
            new_cluster = [draw_patch]
            patch_cluster_identifier[draw_patch] = len(cluster_pool)

            # repeatedly loop over the NEW elements in the cluster to identify and add neighbours
            starting_index = 0
            while starting_index < len(new_cluster):
                for patch_index in range(starting_index, len(new_cluster)):
                    patch = new_cluster[starting_index]

                    # check if patch has any neighbours not in the cluster
                    if len(neighbours_list[patch]) > 0:
                        for other_patch in neighbours_list[patch]:
                            if other_patch not in new_cluster:
                                new_cluster.append(other_patch)
                                patch_cluster_identifier[other_patch] = len(cluster_pool)
                                patch_pool.remove(other_patch)
                starting_index += 1

            # add the cluster to the cluster pool
            cluster_pool.append(new_cluster)

        # Next, we identify the cluster(s) which have the largest size, and (if multiple) choose one at random:
        num_clusters = len(cluster_pool)
        main_cluster = cluster_pool[random.choice([x for x in range(num_clusters) if len(
            cluster_pool[x]) == max(len(cluster_pool[y]) for y in range(num_clusters))])]

        # Now, while the patch size is beneath the minimum threshold, iterate over each patch in the cluster and
        # seek the minimum Euclidean distance in space to a patch outwith the cluster.
        # Choose one and merge its respective cluster.
        while len(main_cluster) < minimum_cluster_size:
            smallest_distance = float('inf')
            possible_patch_pairs = []
            X = main_cluster
            Y = 1
            for patch in main_cluster:
                for other_patch in range(num_patches):
                    if other_patch not in main_cluster:
                        distance = np.linalg.norm(position_array[patch, :] - position_array[other_patch, :])

                        # also check for wrapping distance in a WRAPPED LATTICE and consider that IF it is shorter:
                        if graph_type=="lattice" and graph_para["IS_LATTICE_WRAPPED"]:
                            if np.abs(position_array[patch, 0] - position_array[other_patch,0]) == num_columns - 1:
                                wrapped_x = 1.0
                            else:
                                wrapped_x = np.abs(position_array[patch, 0] - position_array[other_patch,0])
                            if np.abs(position_array[patch, 1] - position_array[other_patch,1]) == num_rows - 1:
                                wrapped_y = 1.0
                            else:
                                wrapped_y = np.abs(position_array[patch, 1] - position_array[other_patch,1])
                            wrapped_distance = np.linalg.norm([wrapped_x, wrapped_y])
                            distance = min(distance, wrapped_distance)

                        # is the distance a minimum?
                        if distance <= smallest_distance:
                            possible_patch_pairs.append([patch, other_patch])
                            if distance < smallest_distance:
                                smallest_distance = distance
                                possible_patch_pairs = [[patch, other_patch]]

            # make a choice:
            chosen_patch_pair = random.choice(possible_patch_pairs)
            adjacency_array[chosen_patch_pair[0], chosen_patch_pair[1]] = 1
            adjacency_array[chosen_patch_pair[1], chosen_patch_pair[0]] = 1
            # merge the clusters
            main_cluster.extend(cluster_pool[int(patch_cluster_identifier[chosen_patch_pair[1]])])

    return adjacency_array



def generate_patch_continuous_property(num_patches, property_para, adjacency_array, position_array,
                                       clique_membership, patch_habitat_array):
    # used for patch SIZE and patch QUALITY

    property_rule = property_para["PATCH_PROPERTY_RULE"]
    # options:
    # manual, random_uniform, random_normal, habitat_normal, clique_normal,
    # balanced_tree_self_similar, auto-correlation, gradient

    patch_property_array = np.zeros(shape=(num_patches, 1))
    min_patch_value = property_para["MIN_VALUE"]
    # error check:
    if min_patch_value <= 0.0:
        raise Exception("Minimum value MUST be strictly positive.")
    max_patch_value = property_para["MAX_VALUE"]

    if property_rule == "manual":
        specified_list = property_para["PATCH_PROPERTY_MANUAL_SPEC"]
        if len(specified_list) == num_patches:
            # in this case we have manually specified the patch values as a list - length MUST match num_patches
            for patch_num in range(num_patches):
                # check is valid:
                patch_value = specified_list[patch_num]
                if min_patch_value <= patch_value <= max_patch_value:
                    patch_property_array[patch_num, 0] = patch_value
                else:
                    raise Exception("Unsuitable patch property value is specified.")
        else:
            raise Exception("Patch property list is not the correct length.")

    elif property_rule == "random_uniform":
        patch_property_array[:, 0] = min_patch_value + (
                max_patch_value - min_patch_value) * np.random.rand(num_patches, 1)

    elif property_rule == "random_normal":
        patch_property_normal_mean = property_para["PATCH_PROPERTY_NORMAL_MEAN"]
        patch_property_normal_sd = property_para["PATCH_PROPERTY_NORMAL_SD"]
        patch_property_array[:, 0] = np.fmin(max_patch_value, np.fmax(
            min_patch_value, np.random.normal(patch_property_normal_mean, patch_property_normal_sd, num_patches)))

    elif property_rule == "habitat_normal":
        # A unique normal distribution per habitat type. Simply use SD=0 for uniform value per habitat type.
        habitat_dict = property_para["HABITAT_NORMAL_DICT"]
        unique_habitats = list(np.unique(patch_habitat_array))  # list habitat types actually in the generated network
        # check all assigned a distribution (noting the generated habitats may be a proper subset of ALL habitat types):
        if all(i in habitat_dict for i in unique_habitats):
            for patch_num in range(num_patches):
                habitat_num = patch_habitat_array[patch_num, 0]
                patch_property_array[patch_num, 0] = min(max_patch_value, max(min_patch_value, np.random.normal(
                    habitat_dict[habitat_num]["mean"], habitat_dict[habitat_num]["sd"])))
        else:
            raise Exception("Habitat dictionary does not feature all habitat types present at generation.")

    elif property_rule == "clique_normal":
        # A unique normal distribution per clique. Simply use SD=0 for uniform value per habitat type.
        # REQUIRES "GRAPH_TYPE=cliquey_networks", although this is checked indirectly by examining the clique_membership
        # array which would only be non-trivial if generated by that previous selection.
        clique_dict = property_para["CLIQUE_NORMAL_DICT"]
        unique_cliques = list(np.unique(clique_membership))
        if len(unique_cliques) > 1 and all(i in clique_dict for i in unique_cliques):
            for patch_num in range(num_patches):
                clique_num = clique_membership[patch_num]
                patch_property_array[patch_num, 0] = min(max_patch_value, max(min_patch_value, np.random.normal(
                    clique_dict[clique_num]["mean"], clique_dict[clique_num]["sd"])))
        else:
            raise Exception("Clique dictionary is not the correct length.")

    elif property_rule == "balanced_tree_self_similar":
        # Self-similar trees obeying Horton laws.
        # REQUIRES "GRAPH_TYPE=balanced_tree" which ensures self-similar branching according to a branch ratio.
        ss_ratio = property_para["TREE_SS_RATIO"]  # self-sim ratio of patch SIZE/QUALITY to accompany the branch ratio.
        patch_property_array[0, 0] = min(max_patch_value,
                                         max(min_patch_value, property_para["TREE_INITIAL_PATCH_VALUE"]))
        if ss_ratio > 0.0 and property_para["TREE_INITIAL_PATCH_VALUE"] > 0.0:
            for patch_num in range(1, num_patches):
                for possible_parent in range(0, patch_num):
                    if adjacency_array[patch_num, possible_parent] == 1:
                        # parent identified
                        patch_property_array[patch_num, 0] =  min(max_patch_value, max(
                            min_patch_value, patch_property_array[possible_parent, 0] * ss_ratio))
                        break
        else:
            raise Exception("Tree SS ratio or initial patch value are not positive scalars.")

    elif property_rule == "auto_correlation":
        auto_correlation = property_para["SPATIAL_AUTO_CORRELATION"]
        # seed some initial values drawn from uniform distribution:
        for seed_patch in range(int(np.floor(np.sqrt(num_patches)))):
            patch_property_array[int(seed_patch ** 2.0), 0] = min_patch_value + np.random.rand() * (
                    max_patch_value - min_patch_value)
        # then randomise the list of patches to assign so as not to bias towards the initial group
        patch_list = [_ for _ in range(num_patches)]
        random.shuffle(patch_list)
        for patch in patch_list:
            # check this patch has not yet been assigned
            if patch_property_array[patch, 0] == 0.0:
                # initialise count and mean value of neighbours for whom value is already assigned:
                num_assigned_neighbours = 0
                property_sum = 0.0
                # iterate over those neighbors who have already been assigned their property value (so it is NON-ZERO):
                for other_patch in range(patch):
                    if adjacency_array[patch, other_patch] == 1 and patch_property_array[other_patch, 0] != 0.0:
                        num_assigned_neighbours += 1
                        property_sum += patch_property_array[other_patch, 0]
                draw = min_patch_value + np.random.rand() * (max_patch_value - min_patch_value)
                if num_assigned_neighbours > 0:
                    property_mean = property_sum / float(num_assigned_neighbours)
                    temp_value = draw + auto_correlation * (property_mean - draw)
                    # auto_corr = 0 => draw
                    # auto_corr = 1 => mean
                    # auto_corr = -1 => 2 draw - mean (i.e. same distance on other side of draw)
                else:
                    temp_value = draw
                # check against max and min
                patch_property_array[patch, 0] = min(max(min_patch_value, temp_value), max_patch_value)

    elif property_rule == "gradient":
        if num_patches == 1:
            patch_property_array = min_patch_value + np.random.rand() * (max_patch_value - min_patch_value)
        else:
            fluctuation = property_para["GRADIENT_FLUCTUATION"]
            axis = property_para["GRADIENT_AXIS"]  # options: x, y, x+y
            if axis == "x":
                value_vector = position_array[:, 0]
            elif axis == "y":
                value_vector = position_array[:, 1]
            elif axis == "x+y":
                value_vector = position_array[:, 0] + position_array[:, 1]
            else:
                raise Exception("Axis not chosen correctly.")
            min_pos = np.amin(value_vector)
            max_pos = np.amax(value_vector)
            if max_pos == min_pos:
                raise Exception("No variation along the axis specified.")
            else:
                patch_property_array[:, 0] = np.fmin(max_patch_value, np.fmax(min_patch_value, min_patch_value + (
                        value_vector - min_pos) * (max_patch_value - min_patch_value) / (
                        max_pos - min_pos) + fluctuation * np.random.rand(num_patches,)))

    else:
        raise Exception("No valid patch property specification selected.")

    return patch_property_array


def generate_habitat_type(num_habitats, num_patches, generated_habitat_set, generated_habitat_probabilities,
                          adjacency_array, position_array, graph_para, clique_membership):
    actual_habitat_list = list(generated_habitat_set)  # needs to be ordered for weighting the probability vector
    actual_num_habitats = len(actual_habitat_list)
    auto_correlation = graph_para["HABITAT_SPATIAL_AUTO_CORRELATION"]
    is_habitat_probability_rebalanced = graph_para["IS_HABITAT_PROBABILITY_REBALANCED"]
    is_clusters = graph_para["IS_HABITAT_CLUSTERS"]
    is_chess_bind_habitat_to_size = graph_para["IS_CHESS_BIND_HABITAT_TO_SIZE"]
    cluster_size = graph_para["HABITAT_CLUSTER_SIZE"]
    cluster_type_str = graph_para["HABITAT_CLUSTER_TYPE_STR"]
    is_habitat_clique = graph_para["CLIQUE_PARA"]["IS_HABITAT_CLIQUE"]
    habitat_array = np.zeros(shape=(num_patches, 1))
    # error check:
    if generated_habitat_probabilities is not None:
        if len(generated_habitat_probabilities) != num_habitats:
            raise Exception("The vector of generated habitat probabilities should match the TOTAL habitats, NOT the "
                            "set of actual habitats to include at initial generation.")

    if (is_habitat_clique and graph_para["GRAPH_TYPE"] == "cliquey_network" and
            graph_para["GRAPH_LAYOUT"] == "cliquey_network"):
        #
        # If building clique networks, there are 5 options:
        #
        # [NOT THIS IF BLOCK]
        # 0. is_habitat_clique == False => patches will be assigned habitat type simply by base probability.
        #
        # [IN THIS IF BLOCK] Otherwise, is_habitat_clique == True, and we place the habitats by clique.
        # In this case, patches are already assigned discrete cliques, which are all now assigned the same habitat.
        # 1. clique_para["CLIQUE_HABITATS"] is not None
        #       - this means that cliques are assigned habitat by size.
        #       - (i) if clique_para["ADJACENCY_TYPE"] == "habitat_based" then this will already have been carried out
        #           "early" so that the habitats can be used to then govern patch adjacency (which is usually
        #           determined by calling the _adjacency() *before* this _habitat_type() function).
        #       - (ii) otherwise we simply do that now.
        # 2. provided there are habitat-based probabilities, then we use that to draw a habitat type for each clique.
        # 3. if is_habitat_clique == True, but both clique_para["CLIQUE_HABITATS"] and generated_habitat_probabilities
        #   are None, then we simply randomly choose a habitat type for the clique.
        #
        clique_para = graph_para["CLIQUE_PARA"]
        if clique_para["ADJACENCY_TYPE"] == "habitat_based":  # Option 1.(i)
            # in this case, it has already been determined "early" in order to assign links based on this
            for patch_num in range(num_patches):
                habitat_array[patch_num, 0] = clique_membership[patch_num, 2]

        else:
            if clique_para["CLIQUE_HABITATS"] is not None:  # Option 1.(ii)
                for patch_num in range(num_patches):
                    habitat_array[patch_num, 0] = clique_para["CLIQUE_HABITATS"][clique_membership[patch_num, 1]]
            else:
                # habitats uniform by clique, but not related to clique size
                habitat_array[:, 0] = generate_habitat_by_clique_not_size(
                    clique_membership=clique_membership,
                    num_patches=num_patches,
                    generated_habitat_probabilities= generated_habitat_probabilities,
                    actual_habitat_list=actual_habitat_list,
                )

    elif is_clusters:
        # In this case (compatible with "grid" layout), we assign the habitats in clusters of the required size
        # using cluster_functions.cluster_next_element() from a choice of box, star,
        # chain, or also (not useful for this application) random or disconnected.
        #
        if cluster_type_str == "chess_box":
            # if selected, we draw possibles using "box" type but impose additional selection criteria in this function
            # which try to replicate a chessboard design.
            cluster_type_str = "box"
            is_chess = True
        else:
            is_chess = False

        unassigned_patches = [x for x in range(num_patches)]
        cluster_habitat_num = -1
        cluster_size_num = 0
        cluster_min_x = 0
        previous_min_x = 0

        # if cluster_size is a single value, convert to an equivalent list:
        if is_chess_bind_habitat_to_size:
            # if we have required the different cluster sizes to correspond to specific habitat types, check that
            #  condition here, but note this ONLY applies as a sub-option for chess_box.
            if is_chess and type(cluster_size) == list and len(cluster_size) == actual_num_habitats:
                cluster_size_list = cluster_size
            else:
                raise Exception("Habitat cluster options do not match: IS_CHESS_BIND_HABITAT_TO_SIZE is True, so we "
                                "need type CHESS_BOX, and length of cluster size list should match size of "
                                "main_para[INITIAL_HABITAT_SET].")
        else:
            if type(cluster_size) == int:
                cluster_size_list = [cluster_size]
            elif type(cluster_size) == list:
                cluster_size_list = cluster_size
            else:
                raise Exception("Wrong input form for habitat cluster size - should be single integer, or a list.")

        while len(unassigned_patches) > 0:
            # note that this does not need to be "< cluster_size" as the fail-mechanisms here will also cover the
            # remainder patches that need to be assigned

            # draw first patch in each cluster, then get the rest from repeated calls to cluster_next_element()
            if is_chess:
                # for chessboard, draw the lowest numbered patch - i.e. we fill from the lower-left of the lattice
                draw_num = unassigned_patches[0]
            else:
                # draw first patch in each cluster randomly
                draw_num = random.choice(unassigned_patches)
            current_cluster = [draw_num]
            unassigned_patches.remove(draw_num)  # not occurring within a loop over unassigned_patches strictly

            while len(current_cluster) < cluster_size_list[cluster_size_num]:
                # draw next elements
                possible_nums = cluster_next_element(adjacency_matrix=adjacency_array,
                                                patch_list=None,
                                                current_cluster=current_cluster,
                                                actual_patch_nums=unassigned_patches,
                                                cluster_arch_type=cluster_type_str)
                if len(possible_nums) == 0:
                    break
                else:

                    if is_chess:
                        # these constraints try to produce cyclic clusters of habitat types

                        # check if box is currently more tall than wide
                        cluster_min_x = np.min([position_array[k, 0] for k in current_cluster])
                        cluster_max_x = np.max([position_array[k, 0] for k in current_cluster])
                        cluster_min_y = np.min([position_array[k, 1] for k in current_cluster])
                        cluster_max_y = np.max([position_array[k, 1] for k in current_cluster])
                        cluster_height = cluster_max_y - cluster_min_y + 1
                        cluster_width = cluster_max_x - cluster_min_x + 1

                        # remove elements that were included due to lattice wrap
                        for possible_element in list(possible_nums):  # deliberately create a DUMMY COPY to iterate over
                            if (position_array[possible_element, 0] > cluster_max_x + 1 or
                                position_array[possible_element, 1] > cluster_max_y + 1 or
                                position_array[possible_element, 0] < cluster_min_x - 1 or
                                position_array[possible_element, 1] < cluster_min_y - 1):
                                possible_nums.remove(possible_element)

                        if len(possible_nums) == 0:
                            # break again if all possibilities removed
                            break

                        desired_height = int(np.sqrt(min(cluster_size_list)))
                        desired_width = int((cluster_size_list[cluster_size_num]) / np.sqrt(min(cluster_size_list)))
                        # check if there is a missing piece to fill in (just find the first one) due to unevenness
                        is_back_fill = False
                        back_fill_num = 0
                        for possible_num in possible_nums:
                            if position_array[possible_num, 0] < cluster_min_x:
                                is_back_fill = True
                                back_fill_num = possible_num
                                break
                        # now go through the hierarchical ruleset
                        if len(current_cluster) == 1:
                            # make taller
                            draw_num = possible_nums[-1]
                        elif is_back_fill:
                            # back fill
                            draw_num = back_fill_num
                        elif cluster_height < desired_height:
                            # make taller
                            draw_num = possible_nums[-1]
                        elif cluster_width < desired_width:
                            # make wider
                            draw_num = possible_nums[0]
                        else:
                            # check will the next random choice lead to going beyond max desired height? Prefer wider
                            next_draw_ensures_over = True
                            for possible_num in possible_nums:
                                if position_array[possible_num, 0] < cluster_max_x and position_array[
                                    possible_num, 1] < cluster_max_y:
                                    next_draw_ensures_over = False
                                    break
                            if next_draw_ensures_over:
                                draw_num = possible_nums[0]
                            else:
                                draw_num = random.choice(possible_nums)
                    else:
                        draw_num = random.choice(possible_nums)
                    current_cluster.append(draw_num)
                    unassigned_patches.remove(draw_num)  # deletion does not occur strictly within a loop over the list

            # When cluster is full size or no possible new members could be found, determine a habitat type
            first_patch_num = current_cluster[0]
            lower_y = position_array[first_patch_num, 1] - 1

            # Possibilities for IS_HABITAT_CLUSTERS:
            # - chess board, not bound, size = 1 (creates a chessboard with row offset if necessary)
            # - chess board, not bound, size > 1 (creates a chessboard but habitat types minimise border overlap)
            # - chess board, bound, size = num habitats (creates a chessboard and habitat types cycle with size)
            # - not a chess board, size = 1 (draws repeated clusters of one size, cycles habitat types)
            # - not a chess board, size > 1 (draws clusters, cycles habitat types and sizes,
            #       so set size == num habitats to bind size and habitat type and lock their cycles in phase)

            if is_chess and not is_chess_bind_habitat_to_size and  len(
                    cluster_size_list) > 1 and position_array[first_patch_num, 1] != 0:
                # But first, if it is a chessboard but we have multiple cluster sizes which are not bound to habitat
                # types, and we are not still on the first row of clusters, determine if a shift would reduce overlap:
                lower_x_list = []
                # we find the x-position of all bottom-row patches in the cluster
                for patch_clu in current_cluster:
                    if position_array[patch_clu, 1] == position_array[first_patch_num, 1]:
                        lower_x_list.append(position_array[patch_clu, 0])
                # and then we find all the patches directly beneath them and check the frequency of the habitat types
                border_habitat_frequency = np.zeros([actual_num_habitats, 1])
                for test_patch in range(first_patch_num):
                    if position_array[test_patch, 1] == lower_y and position_array[test_patch, 0] in lower_x_list:
                        border_habitat_frequency[int(habitat_array[test_patch, 0])] += 1
                # now choose (one of) the least represented habitat types, excepting the previous habitat type
                if cluster_min_x >= previous_min_x:  # (but we do allow it if there has been a ribbon reset)
                    border_habitat_frequency[cluster_habitat_num] += 9999999999.0 * int(max(cluster_size_list))
                cluster_habitat_num = random.choice(list(np.where(
                    border_habitat_frequency == np.min(border_habitat_frequency))[0]))
            else:
                # Iterate the next habitat type for the subsequent cluster
                cluster_habitat_num = np.mod(cluster_habitat_num + 1, actual_num_habitats)

                # But also check if it is a proper chessboard, and the ribbon has reset - then if an offset is required?
                if is_chess and not is_chess_bind_habitat_to_size and len(cluster_size_list) == 1:
                    if position_array[first_patch_num, 1] != 0 and cluster_min_x < previous_min_x:
                        lower_x = position_array[first_patch_num, 0]
                        for test_patch in range(first_patch_num):
                            if position_array[test_patch, 0] == lower_x and position_array[test_patch, 1] == lower_y:
                                if int(habitat_array[test_patch, 0]) == cluster_habitat_num:
                                    # iterate again!
                                    cluster_habitat_num = np.mod(cluster_habitat_num + 1, actual_num_habitats)

            # now assign all members the selected habitat type
            for patch_num in current_cluster:
                habitat_array[patch_num, 0] = cluster_habitat_num
            # finally iterate the size of the cluster
            cluster_size_num = np.mod(cluster_size_num + 1, len(cluster_size_list))
            previous_min_x = cluster_min_x

    else:
        specified_habitat_dict = graph_para["HABITAT_TYPE_MANUAL_OVERWRITE"]  # only for overwriting specific patches
        # If non-empty, this should be of the form {patch_num: habitat_type_num}, so check now for errors:
        if specified_habitat_dict is not None:
            if type(specified_habitat_dict) is not dict or len(specified_habitat_dict) > num_patches:
                raise Exception("Graph HABITAT_TYPE_MANUAL_OVERWRITE has incorrect format.")
            for key, value in specified_habitat_dict.items():
                if key < 0 or key >= num_patches or value not in actual_habitat_list:
                    raise Exception("Graph HABITAT_TYPE_MANUAL_OVERWRITE has {key: value} error.")

        specified_habitat_all_list = graph_para["HABITAT_TYPE_MANUAL_ALL_SPEC"]  # for specifying ALL patches
        if specified_habitat_all_list is not None and len(specified_habitat_all_list) == num_patches:
            # in this case we have manually specified the habitat types as a list
            for patch in range(num_patches):
                # check is valid:
                habitat_type = specified_habitat_all_list[patch]
                if habitat_type in actual_habitat_list:
                    habitat_array[patch, 0] = habitat_type
                else:
                    raise Exception("Unsuitable habitat type num is specified.")

        elif specified_habitat_all_list is None:
            # otherwise generate habitats probabilistically

            # except any manually overwritten patches
            list_of_already_assigned = []
            list_of_unassigned = [x for x in range(num_patches)]
            if specified_habitat_dict is not None and len(specified_habitat_dict) > 0:
                for manual_patch_num in specified_habitat_dict:
                    habitat_array[manual_patch_num, 0] = specified_habitat_dict[manual_patch_num]
                    list_of_already_assigned.append(manual_patch_num)
                    list_of_unassigned.remove(manual_patch_num)

            if len(actual_habitat_list) == 1:
                # if there is only one habitat type to generate from, do that here and skip the probability process
                for patch_num in list(list_of_unassigned):  # create a DUMMY LIST to iterate over
                    habitat_array[patch_num, 0] = actual_habitat_list[0]
                    list_of_already_assigned.append(patch_num)
                    list_of_unassigned.remove(patch_num)

            else:
                # base probability vector
                if generated_habitat_probabilities is not None:
                    base_probability = np.zeros(shape=(actual_num_habitats, 1))
                    for habitat_type in actual_habitat_list:
                        base_probability[habitat_type, 0] = generated_habitat_probabilities[habitat_type]
                else:
                    # uniform
                    base_probability = np.ones(shape=(actual_num_habitats, 1))
                # normalise
                norm_base_probability = normalise_matrix(base_probability)

                # while there are patches still to assign a habitat type to...
                while len(list_of_unassigned) > 0:

                    # select an unassigned patch number totally at random (i.e. uniform probability)
                    patch_num = np.random.choice(list_of_unassigned)

                    # construct probability arrays of existing distributions
                    neighbour_probability = np.zeros(shape=(actual_num_habitats, 1))
                    existing_probability = np.zeros(shape=(actual_num_habitats, 1))

                    if len(list_of_already_assigned) > 0:
                        # iterate over those patches who have already been assigned their habitats
                        for other_patch in list_of_already_assigned:
                            # only those already assigned habitats
                            if adjacency_array[patch_num, other_patch] == 1:
                                # neighbours
                                neighbour_probability[actual_habitat_list.index(
                                    int(habitat_array[other_patch, 0])), 0] += 1
                            if is_habitat_probability_rebalanced:
                                # all patches
                                existing_probability[actual_habitat_list.index(
                                    int(habitat_array[other_patch, 0])), 0] += 1

                        # normalise the previous-patch-weighted distribution (so that auto-correlation is independent of
                        # the number of neighbouring patches that have already been assigned their habitat types)
                        norm_neighbour_probability = normalise_matrix(neighbour_probability)

                        # are the base probabilities adaptive?
                        if is_habitat_probability_rebalanced:
                            total_assigned = np.sum(existing_probability)
                            anti_probability = np.zeros(shape=(actual_num_habitats, 1))
                            for habitat_type in range(actual_num_habitats):
                                anti_probability[habitat_type, 0] = (1.0 - existing_probability[habitat_type, 0]
                                                                     / total_assigned)\
                                                                    * norm_base_probability[habitat_type, 0]
                            norm_mod_base_probability = normalise_matrix(anti_probability)
                        else:
                            norm_mod_base_probability = norm_base_probability

                        # if neighbours, then weight neighbour consideration by (possibly modified) base probability
                        final_neighbour_probability = np.zeros(shape=(actual_num_habitats, 1))
                        if np.sum(norm_neighbour_probability) != 0.0:
                            for habitat_type in range(actual_num_habitats):
                                final_neighbour_probability[habitat_type, 0
                                ] = norm_neighbour_probability[habitat_type, 0] * norm_mod_base_probability[
                                    habitat_type, 0]
                            final_neighbour_probability = normalise_matrix(final_neighbour_probability)

                        # combine both parts and weight by auto-correlation and complement respectively
                        combined_probability = auto_correlation * final_neighbour_probability + (
                                1.0 - auto_correlation) * norm_mod_base_probability

                        # check if negative entries
                        norm_combined_probability = np.zeros(shape=(actual_num_habitats, 1))
                        for habitat_type in range(actual_num_habitats):
                            norm_combined_probability[habitat_type, 0] = max(0.0, combined_probability[habitat_type, 0])

                        # then re-normalise but reset to the (modified) base probability if zero
                        if np.sum(norm_combined_probability) == 0.0:
                            norm_combined_probability = norm_mod_base_probability
                        norm_combined_probability = normalise_matrix(norm_combined_probability)

                    else:
                        # this is necessary for the possibility: auto_correlation = -1 and NO patches are specified in
                        # advance, so that the first draw still defaults to the base probabilities regardless without
                        # incurring a division by zero.
                        norm_combined_probability = norm_base_probability

                    # then draw the habitat type number from this distribution
                    habitat_array[patch_num, 0] = actual_habitat_list[np.random.choice(
                        actual_num_habitats, p=np.transpose(norm_combined_probability)[0])]

                    # update status tracking
                    list_of_already_assigned.append(patch_num)
                    list_of_unassigned.remove(patch_num)  # not deleting within a loop indexed by list_of_unassigned
        else:
            raise Exception("The graph_para option 'HABITAT_TYPE_MANUAL_ALL_SPEC' should be either None or a list of"
                            " length equal to the number of patches.")

    # finally, regardless of the habitat assignment method, if "noise" then randomly swap patches
    if graph_para["HABITAT_NOISE"] > 0.0 and actual_num_habitats > 1:
        for patch_num in range(num_patches):
            # do we swap the habitat of this patch?
            draw = np.random.binomial(n=1, p=graph_para["HABITAT_NOISE"])
            if draw:
                # get the current habitat and the list of other habitats to swap to
                this_habitat = habitat_array[patch_num, 0]
                swap_list = deepcopy(actual_habitat_list)
                swap_list.remove(this_habitat)
                # make the exchange
                habitat_array[patch_num, 0] = random.choice(swap_list)

    return habitat_array


def normalise_matrix(input_matrix):
    input_sum = np.sum(input_matrix)
    if input_sum != 0.0:
        output_matrix = input_matrix / input_sum
    else:
        output_matrix = np.zeros(shape=np.shape(input_matrix))
    return output_matrix


def generate_habitat_species_scores(num_species, num_habitats, generated_spec, score_type):
    if generated_spec[score_type]["IS_SPECIES_SCORES_SPECIFIED"]:
        # The feeding or traversal scores are manually specified for each (habitat, species) pair.
        array = np.zeros([num_habitats, num_species])
        data = generated_spec[score_type]["HABITAT_SCORES"]
        if list(data.keys()) != [x for x in range(num_habitats)]:
            raise Exception(f'Error with HABITAT_SCORES: {score_type}')
        for habitat in data:
            if len(data[habitat]) != num_species:
                raise Exception(f'Error with HABITAT_SCORES: {score_type}')
            else:
                array[habitat, :] = data[habitat]
    else:
        # Otherwise generate them from the provided interval.
        min_score = generated_spec[score_type]["MIN_SCORE"]
        max_score = generated_spec[score_type]["MAX_SCORE"]
        if 0 <= min_score < max_score <= 1.0:
            array = min_score + np.random.rand(num_habitats, num_species) * (max_score - min_score)
        else:
            raise Exception(f"Maximum and minimum values of {score_type} scores not correctly ordered in [0,1]")

    return array


def generate_all_spatial_settings(is_output_files, desc, dir_path, test_set, can_overwrite_existing_dataset,
                                  num_species, num_patches, num_habitats, graph_para, generated_habitat_set,
                                  generated_habitat_probabilities, generated_spec):
    if is_output_files:
        check_and_create_directory(test_set=test_set, dir_path=dir_path,
                                   can_overwrite_existing_dataset=can_overwrite_existing_dataset)
        create_description_file(desc, dir_path=dir_path)

    position_array, clique_membership = generate_patch_position(
        num_patches=num_patches,
        graph_para=graph_para,
        generated_habitat_probabilities=generated_habitat_probabilities,
        generated_habitat_set=generated_habitat_set,
    )

    adjacency_array = generate_patch_adjacency(num_patches=num_patches,
                                               graph_para=graph_para,
                                               position_array=position_array,
                                               clique_membership=clique_membership)

    patch_habitat_array = generate_habitat_type(num_habitats=num_habitats, num_patches=num_patches,
                                                generated_habitat_set=generated_habitat_set,
                                                generated_habitat_probabilities=generated_habitat_probabilities,
                                                adjacency_array=adjacency_array,
                                                position_array=position_array,
                                                graph_para=graph_para,
                                                clique_membership=clique_membership)

    patch_quality_array = generate_patch_continuous_property(num_patches=num_patches,
                                                             property_para=graph_para["QUALITY_PARA"],
                                                             adjacency_array=adjacency_array,
                                                             position_array=position_array,
                                                             clique_membership=clique_membership,
                                                             patch_habitat_array=patch_habitat_array)

    patch_size_array = generate_patch_continuous_property(num_patches=num_patches,
                                                             property_para=graph_para["SIZE_PARA"],
                                                             adjacency_array=adjacency_array,
                                                             position_array=position_array,
                                                             clique_membership=clique_membership,
                                                             patch_habitat_array=patch_habitat_array)

    scores_dict = {}
    for score_type in ["FEEDING", "TRAVERSAL"]:
        scores_dict[score_type.lower()] = generate_habitat_species_scores(num_species=num_species,
                                                                          num_habitats=num_habitats,
                                                                          generated_spec=generated_spec,
                                                                          score_type=score_type)
    if is_output_files:
        save_array(f'{dir_path}/patch_position.csv', position_array)
        save_array(f'{dir_path}/patch_adjacency.csv', adjacency_array)
        save_array(f'{dir_path}/patch_size.csv', patch_size_array)
        save_array(f'{dir_path}/patch_quality.csv', patch_quality_array)
        save_array(f'{dir_path}/patch_habitat_type.csv', patch_habitat_array)
        save_array(f'{dir_path}/habitat_species_feeding.csv', scores_dict["feeding"])
        save_array(f'{dir_path}/habitat_species_traversal.csv', scores_dict["traversal"])
        save_array(f'{dir_path}/clique_membership.csv', clique_membership)

    return position_array, adjacency_array, patch_size_array, patch_quality_array, \
        patch_habitat_array, scores_dict["feeding"], scores_dict["traversal"], clique_membership


# ---------------------- EXECUTE ---------------------- #

def run_sample_spatial_data(parameters, is_output_files=False):
    test_set = parameters["graph_para"]["SPATIAL_TEST_SET"]
    description = parameters["graph_para"]["SPATIAL_DESCRIPTION"]
    can_overwrite_existing_dataset = True
    dir_path = f'spatial_data_files/test_{test_set}'

    print(f"Beginning generation of spatial network {test_set}.")
    # check the habitats
    master_habitat_types_set = parameters["main_para"]["HABITAT_TYPES"]
    for habitat_num in parameters["main_para"]["INITIAL_HABITAT_SET"]:
        if habitat_num not in master_habitat_types_set:
            raise Exception(f'Habitat type {habitat_num} to be used in generation but is not part of the global set.')
    for habitat_num in master_habitat_types_set:
        if habitat_num > len(master_habitat_types_set) or type(habitat_num) is not int:
            raise Exception(f'Habitat type {habitat_num} is not a suitable number.')
    for check_num in range(len(master_habitat_types_set)):
        if check_num not in master_habitat_types_set:
            raise Exception(f'{check_num} is missing from the global set of habitat types.')

    position_array, adjacency_array, patch_size_array, patch_quality_array, patch_habitat_array, \
        habitat_feeding_scores, habitat_traversal_scores, clique_membership \
        = generate_all_spatial_settings(
            is_output_files=is_output_files,
            desc=description,
            dir_path=dir_path,
            test_set=test_set,
            can_overwrite_existing_dataset=can_overwrite_existing_dataset,
            num_species=len(parameters["main_para"]["SPECIES_TYPES"]),
            num_patches=parameters["main_para"]["NUM_PATCHES"],
            num_habitats=len(master_habitat_types_set),
            graph_para=parameters["graph_para"],
            generated_habitat_set=parameters["main_para"]["INITIAL_HABITAT_SET"],
            generated_habitat_probabilities=parameters["main_para"]["INITIAL_HABITAT_BASE_PROBABILITIES"],
            generated_spec=parameters["main_para"]["GENERATED_SPEC"],
        )
    print(f"Test set {test_set} generation complete.")
    return position_array, adjacency_array, patch_size_array, patch_quality_array, \
        patch_habitat_array, habitat_feeding_scores, habitat_traversal_scores, clique_membership


# # so that this method is called when the script is executed
if __name__ == '__main__':
    import sys
    import importlib
    if len(sys.argv) > 1:
        # optionally pass in an argument specifying the particular parameters_???.py file to use
        parameters_file = importlib.import_module(sys.argv[1])
    else:
        # otherwise use "parameters.py" as the default
        parameters_file = importlib.import_module("parameters")
    master_para = getattr(parameters_file, "master_para")
    run_sample_spatial_data(parameters=master_para, is_output_files=True)
