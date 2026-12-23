from source_code.degree_distribution import power_law_curve_fit
from source_code.data_save_functions import update_local_population_nets
from source_code.system_state_functions import (tuple_builder, linear_model_report, rank_abundance,
                                                inter_species_predictions_correlation_coefficients,
                                    )
from source_code.cluster_functions import generate_fast_cluster, draw_partition, partition_analysis
import numpy as np
from copy import deepcopy
from collections import Counter


class System_state:

    def __init__(self, patch_list, species_set, parameters, step=0,
                 patch_adjacency_matrix=None,
                 habitat_type_dictionary=None,
                 habitat_species_traversal=None,
                 habitat_species_feeding=None,
                 current_patch_list=None,
                 dimensions=None,
                 ):
        self.step = step
        self.time = 0
        self.patch_list = patch_list  # use a list, rather than as a dict with patch.number as key, because during
        # perturbations we may remove patches. In such a case, the position in this list (rather than the patch.number)
        # will still match with the corresponding row and column in the adjacency matrix following deletions from both.
        self.initial_patch_list = None
        self.species_set = species_set
        self.static_list = []  # used to hold the names of species whose internal properties are not time-dependent
        self.current_patch_list = current_patch_list
        self.dimensions = dimensions
        self.reserve_list = []
        self.perturbation_history = {}
        self.perturbation_holding = None
        self.distance_metrics_store = {}  # will hold a very deep nested dictionary of measures
        self.complexity_parameters = parameters["main_para"]["COMPLEXITY_ANALYSIS"]
        self.is_record_lesser_lm = parameters["plot_save_para"]["IS_RECORD_AND_PLOT_LESSER_LM"]

        # this requires that the ordering of the species list and of the columns in the external files are identical!
        self.habitat_type_dictionary = habitat_type_dictionary
        self.habitat_species_feeding = habitat_species_feeding
        self.habitat_species_traversal = habitat_species_traversal
        self.patch_adjacency_matrix = patch_adjacency_matrix
        self.initial_patch_adjacency_matrix = None
        # Update all patches
        self.update_all_patches_habitat_based_properties()

        # histories
        # number of patches and the biodiversity are checked every time-step
        self.current_num_patches_history = []
        self.global_biodiversity_history = []
        self.local_biodiversity_history = []
        # other network properties only have changes recorded at initialisation and after a relevant perturbation
        self.habitat_amounts_history = {_: {} for _ in habitat_type_dictionary}  # dict of dict (of time/values)
        self.habitat_spatial_auto_correlation_history = {}  # normalised by the expectation given habitat amounts
        self.habitat_regular_auto_correlation_history = {}  # plain ratio of same-habitat : any-habitat links
        self.num_perturbations = 0
        self.num_restorations = 0
        self.num_perturbations_history = {0: 0}
        self.num_restorations_history = {0: 0}
        self.patch_centrality_history = {}
        self.patch_degree_history = {}
        self.patch_lcc_history = {_: {} for _ in ['all', 'same', 'different'] + list(habitat_type_dictionary.keys())}
        self.degree_distribution_history = {}
        self.degree_dist_power_law_fit_history = {}
        self.total_connections_history = {}  # how many undirected links between different patches?
        self.patch_quality_history = {}
        self.patch_size_history = {}
        self.update_habitat_distributions_history()
        self.update_degree_history()
        self.update_centrality_history(parameters=parameters)
        self.update_quality_history()
        self.update_size_history()
        self.record_xy_adjacency()
        self.partition_complexity = {}

    def update_biodiversity_history(self):
        # this is called EVERY time-step and updates both the local and global properties
        current_found_species_names = set()
        current_local_biodiversity = []
        for patch_num in self.current_patch_list:
            local_biodiversity = 0
            for local_pop in self.patch_list[patch_num].local_populations.values():
                if local_pop.population >= local_pop.species.minimum_population_size:
                    current_found_species_names.add(local_pop.species.name)
                    local_biodiversity += 1
            current_local_biodiversity.append(local_biodiversity)
        self.global_biodiversity_history.append(len(current_found_species_names))
        self.local_biodiversity_history.append(tuple_builder(current_local_biodiversity))

    def update_quality_history(self):
        current_quality_list = []
        for patch_num in self.current_patch_list:
            current_quality_list.append(self.patch_list[patch_num].quality)
        self.patch_quality_history[self.step] = tuple_builder(current_quality_list)

    def update_size_history(self):
        current_size_list = []
        for patch_num in self.current_patch_list:
            current_size_list.append(self.patch_list[patch_num].size)
        self.patch_size_history[self.step] = tuple_builder(current_size_list)

    def update_degree_history(self):
        # record history of network-level averages and SDs of patch degree, patch clustering, and total number of edges
        current_degree_list, current_lcc_list = self.calculate_all_patches_degree()
        self.patch_degree_history[self.step] = tuple_builder(current_degree_list)
        # for average LCC, we need the average over ALL patches, over patches of the SAME habitat type (in general, and
        # separately for EACH habitat type), and over patches of DIFFERENT habitat types (i.e. at least two habitat
        # types represented in the triple).
        habitat_type_lcc_list = {}
        for key in ["all", "same", "different"]:
            habitat_type_lcc_list[key] = [x[key] for x in current_lcc_list]
        # build the lists for each habitat type
        for habitat_type_num in list(self.habitat_type_dictionary.keys()):
            habitat_type_lcc_list[habitat_type_num] = []
        for patch_index, patch_num in enumerate(self.current_patch_list):
            habitat_type_lcc_list[self.patch_list[patch_num].habitat_type_num].append(
                current_lcc_list[patch_index]["same"])
        # take all means and standard deviations and report
        key_list = ["all", "same", "different"] + list(self.habitat_type_dictionary.keys())
        for key in key_list:
            self.patch_lcc_history[key][self.step] = tuple_builder(habitat_type_lcc_list[key])

        # remaining measures:
        self.total_connections_history[self.step] = int(
            (np.sum(current_degree_list) - len(self.current_patch_list)) / 2)
        # determine degree distribution and store
        degree_distribution = Counter(current_degree_list)
        max_degree = np.max(current_degree_list)
        degree_distribution_list = []
        for degree in range(max_degree + 1):
            degree_distribution_list.append(degree_distribution[degree])
        self.degree_distribution_history[self.step] = degree_distribution_list
        self.degree_dist_power_law_fit_history[self.step] = power_law_curve_fit(
            degree_distribution_list=degree_distribution_list)

    def update_centrality_history(self, parameters):
        # update the history of tuples of the average centrality of CURRENT patches (but for all patches in their
        # individual attributes)
        current_centrality_list = self.calculate_all_patches_centrality(parameters=parameters)
        self.patch_centrality_history[self.step] = tuple_builder(current_centrality_list)

    def increment_num_perturbations(self):
        # find the previous amount and add 1
        self.num_perturbations += 1
        self.num_perturbations_history[self.step] = self.num_perturbations

    def increment_num_restorations(self):
        # find the previous amount and add 1
        self.num_restorations += 1
        self.num_restorations_history[self.step] = self.num_restorations

    def update_local_capacity_history(self):
        # this is used for calculating source and sink indices of local populations,
        # which could in principle be altered if we introduced a "change patch size" perturbation in future.
        for patch in self.patch_list:
            for local_population in patch.local_populations.values():
                local_population.record_carrying_capacity_history(step=self.step)

    def update_habitat_distributions_history(self):
        # count the amount of each habitat and the spatial auto-correlation (essentially the a-posteriori probability
        # that two neighbours have the same habitat type) and store history of each.
        norm_sum = 0.0
        auto_cor_sum = 0.0
        temp_habitat_counts = {}
        num_habitat_types = len(self.habitat_type_dictionary)
        if num_habitat_types == 1:
            temp_habitat_counts[0] = len(self.current_patch_list)
            spatial_auto_correlation = 0.0
            regular_auto_correlation = 0.0
        else:
            # more than one habitat type
            for habitat_type_num in self.habitat_type_dictionary:
                temp_habitat_counts[habitat_type_num] = 0
            for starting_index, patch_num_1 in enumerate(self.current_patch_list):
                # only consider patches that are currently present
                temp_habitat_counts[self.patch_list[patch_num_1].habitat_type_num] += 1
                # consider neighbours
                for patch_num_2 in self.current_patch_list[starting_index + 1:]:
                    if self.patch_adjacency_matrix[patch_num_1, patch_num_2] == 1.0:
                        norm_sum += 1.0
                        if self.patch_list[patch_num_1].habitat_type_num == \
                                self.patch_list[patch_num_2].habitat_type_num:
                            auto_cor_sum += 1.0

            if norm_sum == 0.0:
                # if norm_sum is zero (i.e.the graph is fully disconnected)
                spatial_auto_correlation = 0.0
                regular_auto_correlation = 0.0
            else:
                # now determine the probabilities and thus the expected and SD of same-habitat links
                prob_square_sum = 0.0
                for habitat_type_num in self.habitat_type_dictionary:
                    prob_square_sum += (temp_habitat_counts[habitat_type_num] / len(self.current_patch_list)) ** 2.0
                expectation = prob_square_sum
                st_dev = np.sqrt(prob_square_sum - prob_square_sum ** 2.0)
                # now the habitat-probability-normalised spatial auto-correlation of habitats
                if st_dev == 0.0:
                    # all patches have the same habitat type despite there being multiple possibilities
                    spatial_auto_correlation = 1.0
                    regular_auto_correlation = 1.0
                else:
                    # regular (non-normalised) habitat auto-correlation:
                    regular_auto_correlation = auto_cor_sum / norm_sum

                    # normalised by expectation given the habitat probability distribution:
                    spatial_auto_correlation = (auto_cor_sum / norm_sum - expectation) / st_dev
        # Record:
        self.habitat_regular_auto_correlation_history[self.step] = regular_auto_correlation
        self.habitat_spatial_auto_correlation_history[self.step] = spatial_auto_correlation
        for habitat_type_num in self.habitat_type_dictionary:
            self.habitat_amounts_history[habitat_type_num][self.step] = temp_habitat_counts[habitat_type_num]

    def update_all_patches_habitat_based_properties(self):
        for patch in self.patch_list:
            self.update_patch_habitat_based_properties(patch=patch)

    def update_current_patch_history(self):
        self.current_num_patches_history.append(len(self.current_patch_list))

    def calculate_all_patches_degree(self):
        # calculate the degree of each patch and update the set of adjacent patches, and THEN SUBSEQUENTLY we use that
        # to determine the local clustering coefficient
        degree_list = []
        for patch in self.patch_list:
            degree = self.calculate_patch_degree(patch=patch)
            if patch.number in self.current_patch_list:
                degree_list.append(degree)
        # This must be AFTER updating all calculate_patch_degree() because of reliance of patch.set_of_adjacent_patches
        lcc_list = []
        if len(self.current_patch_list) > 0:
            for patch in self.patch_list:
                lcc = self.calculate_lcc(patch=patch)
                if patch.number in self.current_patch_list:
                    lcc_list.append(lcc)  # this is a (patch-length) list of the [all, same, different] LCC's
        return degree_list, lcc_list

    def calculate_all_patches_centrality(self, parameters):
        # calculate the harmonic centrality of the patch
        # use the full patch list to avoid errors
        num_patches = int(len(self.patch_list))
        maximal_iterations = min(int(parameters["main_para"]["MAX_CENTRALITY_MEASURE"]), num_patches)
        minimum_distance_matrix = np.identity(num_patches)
        patch_centrality_vector = np.zeros([num_patches])
        if maximal_iterations > 1:
            path_matrix = deepcopy(self.patch_adjacency_matrix)
            for path_length in range(maximal_iterations):
                for patch_x in range(num_patches):
                    for patch_y in range(num_patches):
                        # matmul causes number of walks to grow so normalise - only need to know when non-zero
                        if path_matrix[patch_x, patch_y] != 0.0:
                            path_matrix[patch_x, patch_y] = 1.0
                            # all this relies on patch_adjacency_matrix always being undirected so [x,y] suffices.
                            if minimum_distance_matrix[patch_x, patch_y] == 0.0:
                                # have found a new connection between previously unreached paths
                                minimum_distance_matrix[patch_x, patch_y] = path_length + 1

                path_matrix = np.matmul(path_matrix, path_matrix)

            # sum reciprocal of non-zero elements (excluding self)
            for patch_x in range(num_patches):
                for patch_y in range(num_patches):
                    if patch_x != patch_y and minimum_distance_matrix[patch_x, patch_y] != 0.0:
                        patch_centrality_vector[patch_x] += 1.0 / minimum_distance_matrix[patch_x, patch_y]
            patch_centrality_vector *= (1.0 / (len(self.current_patch_list) - 1.0))

        centrality_list = []  # to be used for mean, s.d. for the system level history
        for patch in self.patch_list:
            # make sure to iterate through ALL patches as non-current are all still part of the main patch_list
            patch.centrality = patch_centrality_vector[patch.number]
            patch.centrality_history[self.step] = patch_centrality_vector[patch.number]
            if patch.number in self.current_patch_list:
                centrality_list.append(patch.centrality)
        return centrality_list

    def build_all_patches_species_paths_and_adjacency(self, parameters, specified_patch_list=None):
        for patch in self.patch_list:
            if specified_patch_list is None or patch.number in specified_patch_list:
                # By default, rebuild scores and paths for ALL patches
                self.build_species_paths_and_adjacency(patch=patch, parameters=parameters)

    def calculate_lcc(self, patch):
        # determine the lcc of the given patch. This should only be called after all patches have had
        # their .set_of_adjacent_patches updated by calling calculate_patch_degree() for EACH OF THEM
        list_of_neighbours = list(patch.set_of_adjacent_patches)
        num_triangles = [0, 0, 0]  # all, same, different
        num_closed_triangles = [0, 0, 0]  # all, same, different
        lcc = {"all": 0.0, "same": 0.0, "different": 0.0}
        if len(list_of_neighbours) > 1:
            for n_1_index, neighbour_1 in enumerate(list_of_neighbours):
                if neighbour_1 in self.current_patch_list and neighbour_1 != patch.number:
                    for neighbour_2 in list_of_neighbours[n_1_index + 1:]:  # necessarily n_1 not same as n_2
                        if neighbour_2 in self.current_patch_list and neighbour_2 != patch.number:
                            # count this triangle in 'all'
                            num_triangles[0] += 1
                            # now check 'same' or 'different' habitats
                            is_same_habitats = (patch.habitat_type_num == self.patch_list[neighbour_1].habitat_type_num
                                                == self.patch_list[neighbour_2].habitat_type_num)
                            if is_same_habitats:
                                num_triangles[1] += 1
                            else:
                                num_triangles[2] += 1
                            # now determine if the triangle is closed
                            if neighbour_2 in self.patch_list[neighbour_1].set_of_adjacent_patches:
                                num_closed_triangles[0] += 1
                                if is_same_habitats:
                                    num_closed_triangles[1] += 1
                                else:
                                    num_closed_triangles[2] += 1
            for key_index, key in enumerate(["all", "same", "different"]):
                if num_triangles[key_index] > 0:
                    lcc[key] = float(num_closed_triangles[key_index]) / float(num_triangles[key_index])
        # update patch records with this list
        patch.local_clustering = lcc
        patch.local_clustering_history[self.step] = lcc
        return lcc

    def calculate_patch_degree(self, patch):
        # calculate the degree centrality of the patch
        degree = 0
        set_of_adjacent_patches = set({})
        for patch_number in range(np.size(self.patch_adjacency_matrix, 0)):
            if self.patch_adjacency_matrix[patch.number, patch_number] != 0.0 \
                    or self.patch_adjacency_matrix[patch_number, patch.number] != 0.0:
                if patch_number in self.current_patch_list:
                    degree += 1
                    set_of_adjacent_patches.add(patch_number)
        patch.degree = degree
        patch.degree_history[self.step] = degree
        patch.set_of_adjacent_patches = set_of_adjacent_patches
        patch.set_of_adjacent_patches_history[self.step] = list(set_of_adjacent_patches)
        return degree

    def record_xy_adjacency(self):
        for patch_1_num, patch_1 in enumerate(self.patch_list):
            for patch_2 in self.patch_list[patch_1_num + 1:]:
                if np.abs(np.linalg.norm(patch_1.position - patch_2.position) - 1.0) < 0.000001:
                    patch_1.set_of_xy_adjacent_patches.add(patch_2.number)
                    patch_2.set_of_xy_adjacent_patches.add(patch_1_num)

    def update_patch_habitat_based_properties(self, patch):
        # this simply builds/resets the dictionary of the species-specific feeding and traversal scores in this
        # patch given the current habitat. It needs to be called when the patch is initiated,
        # or if the habitat in the patch is changed
        patch.this_habitat_species_feeding = {}
        patch.this_habitat_species_traversal = {}

        if len(self.species_set["list"]) == 1 and np.ndim(self.habitat_species_feeding) == 1 \
                and np.ndim(self.habitat_species_traversal) == 1:
            patch.this_habitat_species_feeding[self.species_set["list"][0].name] = \
                self.habitat_species_feeding[patch.habitat_type_num]
            patch.this_habitat_species_traversal[self.species_set["list"][0].name] = \
                self.habitat_species_traversal[patch.habitat_type_num]
        else:
            for species_number, species in enumerate(self.species_set["list"]):
                patch.this_habitat_species_feeding[species.name] = \
                    self.habitat_species_feeding[patch.habitat_type_num, species_number]
                patch.this_habitat_species_traversal[species.name] = \
                    self.habitat_species_traversal[patch.habitat_type_num, species_number]

    def build_species_paths_and_adjacency(self, patch, parameters):
        # Sets a list of dictionaries containing the shortest path COST (not SCORE) for each species to travel from the
        # current patch to each other patch.
        # The value of this is stored in patch.species_movement_scores dictionary, where species name is the key.
        patch.species_movement_scores = {}
        #
        # take the movement_scores dictionary of arrays, and identify an iterable list of the patches that each species
        # could in principle reach - however we do not account for species-specific movement/foraging thresholds or
        # path-length restrictions here.
        # These are accounted for later, in (along with prey preferences and distance foraging strategy efficiency)
        # the "interacting populations" and "actual_dispersal_targets" methods.
        #
        # Really what we calculate here, and store in the .species_movement_scores, are a set of potential (subject to
        # maximum path length and kappa - for foraging) TRAVEL COSTS to which search cost will later be added, and
        # then conversion to foraging or dispersal score will take place.
        patch.adjacency_lists = {}
        patch.stepping_stone_list = []
        stepping_stone_set = set()
        #
        for species in self.species_set["list"]:
            species_name = species.name

            # use Dijkstra's algorithm for weighted undirected graphs
            # create dictionary of final patch costs for different path step-lengths [from this current patch]
            routes_template = {"routes": {"best": (float('inf'), float('inf'), 0.0, [])}}
            patch_costs = {x: deepcopy(routes_template) for x in range(len(self.patch_list))}

            # zero cost to travel to self (i.e. this patch) for any species
            patch_costs[patch.number]["routes"]["best"] = (0, 0.0, [])  # 0 steps, 0.0 cost, no intermediate steps
            patch_costs[patch.number]["routes"][0] = (0.0, [])

            # list of patches whose shortest path has been found
            visited = []
            not_visited = [x for x in range(len(self.patch_list))]

            while len(not_visited) > 0:

                # identify the shortest tentative cost/distance to reach a currently-unvisited (in this cycle) node
                best_tentative_cost = float('inf')
                best_tentative_length = float('inf')
                best_tentative_path = []
                next_vertex_num = 0
                for possible_next_patch_num in not_visited:
                    tentative_length = patch_costs[possible_next_patch_num]["routes"]["best"][0]
                    tentative_cost = patch_costs[possible_next_patch_num]["routes"]["best"][1]
                    tentative_path = patch_costs[possible_next_patch_num]["routes"]["best"][2]
                    if tentative_cost < best_tentative_cost:
                        next_vertex_num = possible_next_patch_num
                        best_tentative_length = tentative_length
                        best_tentative_cost = tentative_cost
                        best_tentative_path = tentative_path

                # if this cost is still infinity, then quit algorithm as the graph is disconnected
                if best_tentative_cost == float('inf'):
                    break
                else:
                    visited.append(next_vertex_num)
                    not_visited.remove(next_vertex_num)  # this deletion does not occur within "for _ in not_visited"
                    next_patch = self.patch_list[next_vertex_num]
                    if next_patch.this_habitat_species_traversal[species_name] != 0.0:
                        # can you move through this patch?
                        #
                        # now see if a better score to other patches can be achieved through this one
                        for other_patch_num, other_patch in enumerate(self.patch_list):
                            if next_vertex_num != other_patch_num:
                                # not self!
                                if self.patch_adjacency_matrix[next_vertex_num, other_patch_num] == 0.0 \
                                        or other_patch.this_habitat_species_traversal[species_name] <= 0.0:
                                    # can the other patch be entered?
                                    new_path_cost = float('inf')
                                    new_path_length = float('inf')
                                    new_path = []
                                else:
                                    new_path_length = best_tentative_length + 1
                                    new_path = best_tentative_path + [next_vertex_num]
                                    # single-path-cost = patch-size / ( habitat-species-traversal * adjacency-border)
                                    new_path_cost = best_tentative_cost + next_patch.size / (
                                            next_patch.this_habitat_species_traversal[
                                                      species_name] * self.patch_adjacency_matrix[
                                                next_vertex_num, other_patch_num])

                                    # Note: patch_adjacency_matrix is currently binary, so if this branch is reached
                                    # then part of this function will be 1/1;
                                    # However it is included because in the future we may wish to alter this matrix
                                    # such that there are non-uniform size of borders between patch pairs (separately
                                    # from the role of patch size).

                                # is best overall?
                                if new_path_cost < patch_costs[other_patch_num]["routes"]["best"][1]:
                                    patch_costs[other_patch_num]["routes"]["best"] = (
                                        new_path_length, new_path_cost, new_path)
                                # is best for this length?
                                if new_path_length not in patch_costs[other_patch_num]["routes"] or \
                                        new_path_cost < patch_costs[other_patch_num]["routes"][new_path_length][0]:
                                    patch_costs[other_patch_num]["routes"][new_path_length] = (new_path_cost, new_path)
                                # store the target patch size and traversal score for this species
                                patch_costs[other_patch_num]["target_patch_size"] = other_patch.size
                                patch_costs[other_patch_num][
                                    "target_patch_traversal"] = other_patch.this_habitat_species_traversal[species_name]

            # save
            patch.species_movement_scores[species_name] = patch_costs
            # now select those that are theoretically reachable for foraging/direct dispersal from this patch
            # for each species - i.e. if they had infinite dispersal mobility in the CURRENT spatial network
            # with the given paths and habitats (and that the species' inherent properties of being able to
            # traverse certain habitats remains unchanged.
            reachable_patch_nums = []
            for patch_num in patch.species_movement_scores[species_name]:
                if patch.species_movement_scores[species_name][patch_num]["routes"]["best"][1] < float('inf'):
                    reachable_patch_nums.append(patch_num)
            patch.adjacency_lists[species_name] = reachable_patch_nums
            # gather a set of the patches used as stepping stones AND the reachable patches (inc. endpoints) using them
            for target, target_costs in patch_costs.items():
                possible_routes = target_costs["routes"]
                if len(possible_routes["best"][-1]) > 0:
                    for route in possible_routes.values():
                        path_list = route[-1]
                        # but do not count arbitrarily long paths
                        if 0 < len(path_list) <= parameters["main_para"]["ASSUMED_MAX_PATH_LENGTH"] + 1:
                            stepping_stone_set = stepping_stone_set.union(set(path_list + [int(target)]))
        patch.stepping_stone_list = list(stepping_stone_set)
        print(f"...{self.step}: Paths built for patch {patch.number}/{len(self.patch_list) - 1}")

    # --------------------------- SPECIES / COMMUNITY DISTRIBUTION ANALYSIS ----------------------------------------- #
    def update_distance_metrics(self, parameters):
        # Call this to conduct extensive population distribution and community state spatial distribution analysis.
        [network_analysis_species, network_analysis_community_distance, network_analysis_state_probability,
         shannon_entropy, inter_species_predictions_final, inter_species_predictions_average, sar_final, sar_average,
         complexity_final, complexity_average, partition_final, rank_abundance_final,
         rank_abundance_average] = self.distance_metrics(
            parameters=parameters)
        self.distance_metrics_store = {
            "network_analysis_species": network_analysis_species,
            "network_analysis_community_distance": network_analysis_community_distance,
            "network_analysis_state_probability": network_analysis_state_probability,
            "shannon_entropy": shannon_entropy,
            "inter_species_predictions_average": inter_species_predictions_average,
            "inter_species_predictions_final": inter_species_predictions_final,
            "sar_average": sar_average,
            "sar_final": sar_final,
            "complexity_average": complexity_average,
            "complexity_final": complexity_final,
            "partition_final": partition_final,
            "rank_abundance_average": rank_abundance_average,
            "rank_abundance_final": rank_abundance_final,
        }

    def distance_metrics(self, parameters):
        # Analysis of species and community distributions:
        #
        #  * inter-species predictions
        #     – presence
        #     – similarity
        #     – prediction
        #     – correlation
        #     – linear model
        # * shannon
        #     – determines the entropy of the biodiversity distribution and of the community state distribution
        # * network analysis state probability
        #     – binary-summed state
        #         * presence
        #             - probability of presence (plus irrelevant SD) in each subnetwork of this community state
        #         * auto-correlation
        #             - for each state, the network is classified simply as 0/1 in terms of sharing that exact state,
        #               then we get the auto-correlation for this state across various subnetworks (whole, only
        #               between patches of the same or of different habitats, and between specific habitat pairs).
        # * network analysis community distance
        #     – considering the presence/absence state of all species simultaneously (i.e. ignoring population)
        #         * auto-correlation
        #             - for each subnetwork and link type, record the ratio (same state / link)
        #         * degree distribution
        #             - for each subnetwork and link type, record distribution of the manhattan distance between states
        # * network analysis species
        #     – considering the presence/absence state of only this species (i.e. ignoring population)
        #         * presence
        #             - probability of presence (plus irrelevant SD) in each subnetwork of this species
        #         * auto-correlation
        #             - for each subnetwork and link type, record the
        #               ratio (same state [i.e. species is present or absent] / link)
        #     – population analytics:
        #         * average (of normalised by max local population anywhere in system) population in each sub-network
        #         * average (of normalised by max local population anywhere in system) difference in population sizes
        #           across links - recorded as an array with the total difference and the counted links (for
        #           all, same, different, and every specific habitat pairing).
        # * complexity analysis
        #       - species-area relation (SAR), as the count of the number of different species (diversity) in clusters
        #       - complexity information dimension, as the scaling of state complexity (both binary and
        #           population-weighted versions) with cluster size, where complexity is the summed difference between
        #           all the patch-pairs in the cluster.
        #       - partition analysis - identifying the cluster size that yields the maximum possible complexity when
        #           the spatial network is partitioned into clusters and thus viewed at different "resolutions".
        # * species rank-abundance
        #       - the rate of decrease of abundance (total global population) with species' rank by abundance.

        is_record_lm_vectors = parameters["main_para"]["IS_RECORD_METRICS_LM_VECTORS"]
        update_local_population_nets(system_state=self)  # required to update .occupancy attribute of local_populations
        num_patches = len(self.current_patch_list)
        num_species = len(self.species_set["list"])
        species_list = [x.name for x in self.species_set["list"]]

        patch_habitat = []
        patch_neighbours = []
        # Build convenient lists of the important properties for patches which are currently eligible.
        # We should use these (not self.patch_list) for iterating current patches, but when we have the necessary patch
        # number we CAN then use that to access any additional required attributes from patch_list.
        for patch_num in self.current_patch_list:
            patch_habitat.append(self.patch_list[patch_num].habitat_type_num)  # note here that if patches are deleted
            # from the current system state, then the position in this list MIGHT NOT MATCH the patch number.
            patch_neighbours.append(self.patch_list[patch_num].set_of_adjacent_patches)

        # gather the data
        community_state_presence_array = np.zeros([num_patches, num_species])
        community_state_population_array = np.zeros([num_patches, num_species])
        time_averaged_population_array = np.zeros([num_patches, num_species])  # prediction analysis for ave populations
        for species_index, species_name in enumerate(species_list):
            for patch_num in self.current_patch_list:
                # presence/absence
                community_state_presence_array[patch_num, species_index] = \
                    self.patch_list[patch_num].local_populations[species_name].occupancy
                # final population
                community_state_population_array[patch_num, species_index] = self.patch_list[
                    patch_num].local_populations[species_name].population
                # average population
                time_averaged_population_array[patch_num, species_index] = self.patch_list[
                    patch_num].local_populations[species_name].average_population

        if self.complexity_parameters["IS_NETWORK_ANALYSIS"]:
            # per species distance metrics - and species presence probabilities (overall and per habitat type)
            network_analysis_species = {}
            for species_index, species_name in enumerate(species_list):

                max_population = max(community_state_population_array[:, species_index])
                if max_population > 0.0:
                    norm_species_pop_vector = community_state_population_array[:, species_index] / max_population

                    network_analysis_species[species_name] = {
                        "species_presence": self.network_analysis(
                            patch_value_array=community_state_presence_array[:, species_index],
                            patch_habitat=patch_habitat, patch_neighbours=patch_neighbours,
                            is_presence=True, is_distribution=False),

                        "species_population": self.network_analysis(
                            patch_value_array=norm_species_pop_vector,
                            patch_habitat=patch_habitat, patch_neighbours=patch_neighbours,
                            is_presence=True, is_distribution=False),
                    }

            # community distance metrics
            network_analysis_community_distance = self.network_analysis(
                patch_value_array=community_state_presence_array,
                patch_habitat=patch_habitat, patch_neighbours=patch_neighbours,
                is_presence=False, is_distribution=True)

            # each community state probabilities (overall and per habitat type)
            #
            # for each state determine a unique binary identifier
            community_state_binary = np.zeros(num_patches)
            for row_index, row in enumerate(community_state_presence_array):
                binary_identifier = 0
                for column_index, column_value in enumerate(row):
                    binary_identifier += column_value * 2.0 ** column_index
                community_state_binary[row_index] = binary_identifier
            # how many UNIQUE states were identified?
            extant_state_set = set({})
            for state in community_state_binary:
                extant_state_set.add(state)
            # then set the patch-vector by presence-absence just based on presence of each state and analyse
            ordered_state_list = list(extant_state_set)
            ordered_state_list.sort()
            network_analysis_state_probability = {}
            for state in ordered_state_list:
                state_array = np.zeros(num_patches)
                for patch_index, patch_state in enumerate(community_state_binary):
                    if patch_state == state:
                        state_array[patch_index] = 1.0
                network_analysis_state_probability[state] = self.network_analysis(
                    patch_value_array=state_array, patch_habitat=patch_habitat,
                    patch_neighbours=patch_neighbours, is_presence=True, is_distribution=False)
                state_species_list = []
                for species_index in range(len(species_list)):
                    if np.mod(state, int(2.0 ** (species_index + 1))) >= int(2.0 ** species_index):
                        state_species_list.append(species_list[species_index])
                network_analysis_state_probability[state]["state_species_list"] = state_species_list

            # Shannon entropy
            shannon_entropy = self.shannon_entropy(patch_state_array=community_state_presence_array,
                                                   patch_habitat=patch_habitat,
                                                   patch_binary_vector=community_state_binary)
        else:
            network_analysis_state_probability = {}
            network_analysis_community_distance = {}
            network_analysis_species = {}
            shannon_entropy = {}

        # species-species predictions and information scaling dimensions
        #

        # Prepare keys for each habitat (need this first for consistency)
        habitat_type_nums = list(self.habitat_type_dictionary.keys())
        habitat_type_nums.sort()

        # generate sub-networks
        community_presence_sub_networks = self.generate_sub_networks(population_array=community_state_presence_array,
                                                                     patch_habitat=patch_habitat,
                                                                     habitat_type_nums=habitat_type_nums)

        community_state_sub_networks = self.generate_sub_networks(population_array=community_state_population_array,
                                                                  patch_habitat=patch_habitat,
                                                                  habitat_type_nums=habitat_type_nums)

        time_averaged_sub_networks = self.generate_sub_networks(population_array=time_averaged_population_array,
                                                                patch_habitat=patch_habitat,
                                                                habitat_type_nums=habitat_type_nums)

        if self.complexity_parameters["IS_INTER_SPECIES_PREDICTIONS"]:
            # use the non-normalised final population (returns five dictionaries)
            presence_store, similarity_store, prediction_store, correlation_store, linear_model_store = \
                self.inter_species_predictions(sub_networks=community_state_sub_networks,
                                               habitat_type_nums=habitat_type_nums,
                                               is_record_lm_vectors=is_record_lm_vectors)
            inter_species_predictions_final = {
                "presence": presence_store,
                "similarity": similarity_store,
                "prediction": prediction_store,
                "correlation": correlation_store,
                "linear_model": linear_model_store,
            }
            # and the time-averaged populations
            presence_store, similarity_store, prediction_store, correlation_store, linear_model_store = \
                self.inter_species_predictions(sub_networks=time_averaged_sub_networks,
                                               habitat_type_nums=habitat_type_nums,
                                               is_record_lm_vectors=is_record_lm_vectors)
            inter_species_predictions_average = {
                "presence": presence_store,
                "similarity": similarity_store,
                "prediction": prediction_store,
                "correlation": correlation_store,
                "linear_model": linear_model_store,
            }
        else:
            inter_species_predictions_final = {}
            inter_species_predictions_average = {}

        # Now use both the final and time-averaged community populations to determine SAR and complexity at scale
        print(f"Begin complexity-average analysis.")
        sar_average, complexity_average = self.distribution_analysis(
            sub_networks=time_averaged_sub_networks,
            corresponding_binary=None,
            is_record_lm_vectors=is_record_lm_vectors,
            num_species=num_species,
            is_record_partition=False,
        )[0:2]
        print(f"Completed complexity-average analysis.")

        # final analysis includes a best-partition of the binary network
        print(f"Begin complexity-final analysis.")
        sar_final, complexity_final, partition_final = self.distribution_analysis(
            sub_networks=community_state_sub_networks,
            corresponding_binary=community_presence_sub_networks,
            is_record_lm_vectors=is_record_lm_vectors,
            num_species=num_species,
            is_record_partition=True,
        )
        print(f"Completed complexity-final analysis.")

        # Species-rank abundance - fit a log-linear model to the curve of relative global abundance vs. species rank
        if self.complexity_parameters["IS_SRA"]:
            # Calculated from final populations:
            rank_abundance_final = rank_abundance(sub_networks=community_state_sub_networks,
                                                  is_record_lm_vectors=is_record_lm_vectors)
            # Calculated from time-averaged populations:
            rank_abundance_average = rank_abundance(sub_networks=time_averaged_sub_networks,
                                                    is_record_lm_vectors=is_record_lm_vectors)
        else:
            rank_abundance_final = {}
            rank_abundance_average = {}

        return [network_analysis_species, network_analysis_community_distance, network_analysis_state_probability,
                shannon_entropy, inter_species_predictions_final, inter_species_predictions_average,
                sar_final, sar_average, complexity_final, complexity_average, partition_final,
                rank_abundance_final, rank_abundance_average]

    def network_analysis(self, patch_value_array, patch_habitat, patch_neighbours, is_presence, is_distribution):
        # need value, habitat type, and neighbours of each patch for presence, auto_correlation, clustering analysis
        num_patches = len(self.current_patch_list)
        if np.ndim(patch_value_array) == 1:
            max_difference = 1
        else:
            max_difference = np.shape(patch_value_array)[1]  # should be either 1 (for a single species - present or
            # absent, or equal to num_species for the maximum possible difference in states)

        if len(patch_value_array) != num_patches:
            # how many ROWS in the array? Should match length of current_patch_list
            raise Exception("Incorrect dimensions of value array.")

        # set up the required nested dictionaries to hold results
        template_auto_corr = {"all": np.array([0.0, 0.0]),  # (matching pairs, eligible pairs)
                              "same": np.array([0.0, 0.0]),
                              "different": np.array([0.0, 0.0]),
                              }
        template_presence = {}  # define empty dictionaries to clear pre-allocation warnings
        difference_distribution = {}
        if is_presence:
            template_presence = {"all": np.array([0.0, 0.0])}  # (mean, standard deviation)
        if is_distribution:
            difference_distribution = {"all": np.zeros(max_difference + 1),  # includes '0' as a possible difference
                                       "same": np.zeros(max_difference + 1),
                                       "different": np.zeros(max_difference + 1),
                                       }

        # add keys for each habitat, habitat type pair
        habitat_type_nums = list(self.habitat_type_dictionary.keys())
        habitat_type_nums.sort()
        for habitat_type_num_1 in habitat_type_nums:
            if is_presence:
                template_presence[habitat_type_num_1] = np.array([0.0, 0.0])
            for habitat_type_num_2 in habitat_type_nums[habitat_type_num_1:]:
                template_auto_corr[(habitat_type_num_1, habitat_type_num_2)] = np.array([0.0, 0.0])
                if is_distribution:
                    difference_distribution[(habitat_type_num_1, habitat_type_num_2)] = np.zeros(max_difference + 1)

        # presence probability of this configuration
        if is_presence:
            # i.e. skip this for full community states
            template_presence["all"] = np.array([np.mean(patch_value_array), np.std(patch_value_array)])
            for habitat_type_num_1 in habitat_type_nums:
                habitat_subnet = [patch_value_array[x] for x in range(
                    num_patches) if patch_habitat[x] == habitat_type_num_1]
                if len(habitat_subnet) > 0:
                    template_presence[habitat_type_num_1] = np.array([np.mean(habitat_subnet), np.std(habitat_subnet)])

        # auto-correlation
        for patch_num in range(num_patches):
            this_patch_habitat = patch_habitat[patch_num]
            # note that we do *NOT* also calculate this separately for each community state (0-2^N) or
            # species state (0-1, i.e. we do not restrict to counting only over patches where the species was present,
            # but we should be able to easily obtain this average instead if desired since we also store the probability
            # of species presence, and of each community state).
            for patch_neighbour in patch_neighbours[patch_num]:

                # avoid double counting
                if patch_neighbour > patch_num:

                    neighbouring_patch_habitat = self.patch_list[patch_neighbour].habitat_type_num
                    # taxicab / manhattan norm:
                    difference_vector = patch_value_array[patch_num] - patch_value_array[patch_neighbour]
                    if np.ndim(difference_vector) == 0:
                        difference_vector = [difference_vector]
                    l1_difference = np.linalg.norm(difference_vector, ord=1)
                    integer_difference = int(l1_difference)  # only for degree distributions
                    normalised_difference = float(l1_difference) / max_difference
                    similarity = 1.0 - normalised_difference

                    # community difference distributions
                    if is_distribution:
                        # the taxi cab norm (for presence/absence state values) has the advantage of being a
                        # finite set of possible values
                        difference_modifier = 1
                    else:
                        difference_modifier = 0

                    # all
                    template_auto_corr['all'] += [similarity, 1.0]
                    # same
                    if this_patch_habitat == neighbouring_patch_habitat:
                        template_auto_corr['same'] += [similarity, 1.0]
                        if is_distribution:
                            difference_distribution['same'][integer_difference] += difference_modifier
                    else:
                        template_auto_corr['different'] += [similarity, 1.0]
                        if is_distribution:
                            difference_distribution['different'][integer_difference] += difference_modifier
                    # specific habitat combinations
                    small_habitat = min(this_patch_habitat, neighbouring_patch_habitat)  # order them
                    large_habitat = max(this_patch_habitat, neighbouring_patch_habitat)
                    template_auto_corr[(small_habitat, large_habitat)] += [similarity, 1.0]
                    if is_distribution:
                        difference_distribution['all'][integer_difference] += difference_modifier
                        difference_distribution[(small_habitat, large_habitat)][
                            integer_difference] += difference_modifier

        output_dict = {
            "auto_correlation": template_auto_corr,
        }
        if is_presence:
            output_dict["presence"] = template_presence
        if is_distribution:
            output_dict["difference_distribution"] = difference_distribution

        return output_dict

    def shannon_entropy(self, patch_state_array, patch_habitat, patch_binary_vector):
        # Shannon information of community probability distributions:
        #   1. Considering each separate community binary state as a distinct variable value
        #   2. Just of the plain diversity (amount of species)
        # both of these are calculated over the whole system, and over each single-habitat-type subnetwork

        num_patches = len(self.current_patch_list)
        if len(patch_binary_vector) != num_patches:
            # how many ROWS in the array? Should match length of current_patch_list
            raise Exception("Incorrect dimensions of value array.")

        # need to convert patch_binary_vector to just the simplest index of achieved states (up to num_patches)
        found_states = set({})
        for state in patch_binary_vector:
            found_states.add(state)
        found_state_list = list(found_states)
        found_state_list.sort()
        reduced_patch_binary_vector = np.zeros(num_patches)
        for patch_index in range(num_patches):
            reduced_patch_binary_vector[patch_index] = found_state_list.index(patch_binary_vector[patch_index])
        max_state_difference = int(len(found_state_list))
        max_biodiversity = np.shape(patch_state_array)[1] + 1  # add +1 for 'zero' biodiversity

        # add keys for each habitat
        habitat_type_nums = list(self.habitat_type_dictionary.keys())
        habitat_type_nums.sort()

        # this will hold the frequency distributions
        shannon_array = {'all': {
            'total': 0, 'dist_state': np.zeros(max_state_difference), 'dist_biodiversity': np.zeros(max_biodiversity)}}
        for habitat_type_num in habitat_type_nums:
            shannon_array[habitat_type_num] = {'total': 0,
                                               'dist_state': np.zeros(max_state_difference),
                                               'dist_biodiversity': np.zeros(max_biodiversity)}

        # iterate only once over the patches
        for temp_patch_index, patch_row in enumerate(patch_state_array):
            # increment counter for all and for this patch's habitat type
            shannon_array['all']['total'] += 1
            shannon_array[patch_habitat[temp_patch_index]]['total'] += 1
            # identify the state of each patch
            #
            # for bio_diversity
            biodiversity = int(np.sum(patch_row))
            # for full system state
            state_value = int(reduced_patch_binary_vector[temp_patch_index])
            shannon_array['all']['dist_state'][state_value] += 1
            shannon_array['all']['dist_biodiversity'][biodiversity] += 1
            shannon_array[patch_habitat[temp_patch_index]]['dist_state'][state_value] += 1
            shannon_array[patch_habitat[temp_patch_index]]['dist_biodiversity'][biodiversity] += 1

        # Now calculate the shannon entropy for each distribution. This is done for 2 x (num_habitats+1) configurations.
        shannon_entropy = {}
        for key, value in shannon_array.items():
            state_entropy_sum = 0.0
            biodiversity_entropy_sum = 0.0
            if value['total'] > 0.0:
                for state_frequency in value['dist_state']:
                    if state_frequency > 0.0:
                        state_entropy_sum += (state_frequency / value['total']
                                              ) * np.log(state_frequency / value['total'])
                for biodiversity_frequency in value['dist_biodiversity']:
                    if biodiversity_frequency > 0.0:
                        biodiversity_entropy_sum += (biodiversity_frequency / value['total']
                                                     ) * np.log(biodiversity_frequency / value['total'])
            shannon_entropy[key] = {'state': -state_entropy_sum, 'biodiversity': -biodiversity_entropy_sum}
        return shannon_entropy

    def inter_species_predictions(self, sub_networks, habitat_type_nums, is_record_lm_vectors):
        # For each subnetwork (of non-zero size)
        #   – for each (control) species
        #       - for each (control species) radius
        # 		    - for each (response) species
        # 			    - for each (response species) radius
        # 			        A. determine the presence predictions
        #                   B. similarity
        #                   C. species A -> species B (product and root calculation)
        # 				    D. correlation coefficients (for co-variance of populations)
        #                       I. All patches; II. Non-zero [nz] input; III. Adjusted non-minimum [nm] input (> 10x
        #                       species minimum population AND 5% base carrying capacity)
        # 					E. linear model fit
        #                       By default: III. Adjusted non-minimum [nm] input (>%5 of the NORMALISED vector maximum)
        #                       Each conducted for lin-lin, log-lin, and log-log models.
        #                       Optional extras: I. All patches; II. Non-zero [nz] input.
        #

        species_list = [x.name for x in self.species_set["list"]]

        # Prepare the nested storage structures:
        inner_species_val = {species_name: {radius: 0.0 for radius in range(3)} for species_name in species_list}
        outer_species_val = {species_name: {radius: deepcopy(inner_species_val) for radius in range(3)}
                             for species_name in species_list}
        inner_species_dict = {species_name: {radius: {} for radius in range(3)} for species_name in species_list}
        outer_species_dict = {species_name: {radius: deepcopy(inner_species_dict) for radius in range(3)}
                              for species_name in species_list}

        presence_store = {'all': deepcopy(outer_species_val)}
        similarity_store = {'all': deepcopy(outer_species_val)}
        prediction_store = {'all': deepcopy(outer_species_val)}
        correlation_store = {'all': deepcopy(outer_species_dict)}

        # a deeper nest for the linear models:
        linear_nest = {x: {y: {} for y in ["lin-lin", "log-lin", "log-log"]} for x in ["base", "nz", "nm"]}
        inner_species_dict_lm = {species_name: {radius: deepcopy(linear_nest) for radius in range(3)}
                                 for species_name in species_list}
        outer_species_dict_lm = {species_name: {radius: deepcopy(inner_species_dict_lm) for radius in range(3)} for
                                 species_name in species_list}
        linear_model_store = {'all': deepcopy(outer_species_dict_lm)}

        for habitat_type_num in habitat_type_nums:
            presence_store[habitat_type_num] = deepcopy(outer_species_val)
            similarity_store[habitat_type_num] = deepcopy(outer_species_val)
            prediction_store[habitat_type_num] = deepcopy(outer_species_val)
            correlation_store[habitat_type_num] = deepcopy(outer_species_dict)
            linear_model_store[habitat_type_num] = deepcopy(outer_species_dict_lm)

        # Now for each subnetwork:
        for network_key in sub_networks.keys():

            # Check for validity
            current_num_patches = sub_networks[network_key]["num_patches"]
            if current_num_patches > 0:
                current_norm_pop_arrays = sub_networks[network_key]["normalised_population_arrays"]

                # iterate predictor species
                for species_1_index, species_1_name in enumerate(species_list):

                    # iterate ball radius
                    for species_1_ball_radius in range(3):
                        species_1_pop_vector = current_norm_pop_arrays[species_1_ball_radius][:, species_1_index]

                        # check for non-zero predictor population IN TOTAL (given this ball size)
                        if np.sum(species_1_pop_vector) > 0.0:

                            # iterate response species (including self)
                            for species_2_index, species_2_name in enumerate(species_list):

                                # iterate ball radius
                                for species_2_ball_radius in range(3):
                                    species_2_pop_vector = current_norm_pop_arrays[
                                                               species_2_ball_radius][:, species_2_index]

                                    # ANALYSIS:
                                    #

                                    # A. Presence prediction
                                    species_1_pres_vector = np.zeros(current_num_patches)
                                    species_2_pres_vector = np.zeros(current_num_patches)
                                    for patch_index in range(current_num_patches):
                                        species_1_pres_vector[patch_index] = int(
                                            species_1_pop_vector[patch_index] > 0.0)
                                        species_2_pres_vector[patch_index] = int(
                                            species_2_pop_vector[patch_index] > 0.0)
                                    presence = np.dot(
                                        species_1_pres_vector, species_2_pres_vector) / np.sum(species_1_pres_vector)
                                    presence_store[network_key][species_1_name][
                                        species_1_ball_radius][species_2_name][species_2_ball_radius] = presence

                                    # B. Similarity
                                    # sum(sqrt(vector element-wise multiplication))/(sqrt(sum(predictor)*sum(response)))
                                    if np.sum(species_1_pop_vector) == 0.0 or np.sum(species_2_pop_vector) == 0.0:
                                        similarity = 0.0
                                    else:
                                        similarity = np.sum(np.sqrt(np.multiply(
                                            species_1_pop_vector, species_2_pop_vector))) / (
                                                         np.sqrt(np.sum(species_1_pop_vector) * np.sum(
                                                             species_2_pop_vector)))
                                    similarity_store[network_key][species_1_name][
                                        species_1_ball_radius][species_2_name][species_2_ball_radius] = similarity

                                    # C. Prediction
                                    # sum(sqrt(vector element-wise multiplication))/sum(predictor)
                                    prediction = np.sum(np.sqrt(np.multiply(species_1_pop_vector, species_2_pop_vector))
                                                        ) / np.sum(species_1_pop_vector)
                                    prediction_store[network_key][species_1_name][
                                        species_1_ball_radius][species_2_name][species_2_ball_radius] = prediction

                                    #
                                    # Build non-zero input versions for D-II, E-II and non-minimum for D-III, E-III:
                                    #
                                    # list zero-element indices, and indices with (normalised) element <= 5%,
                                    # then delete all at once.
                                    # Recall that these vectors are all normalised!
                                    zero_index_list = []
                                    min_index_list = []
                                    minimum_fraction = 0.05
                                    for _ in range(len(species_1_pop_vector)):
                                        if species_1_pop_vector[_] == 0.0:
                                            zero_index_list.append(_)
                                        if species_1_pop_vector[_] <= minimum_fraction:
                                            min_index_list.append(_)
                                    species_1_pop_vector_nz = np.delete(species_1_pop_vector, zero_index_list)
                                    species_2_pop_vector_nz = np.delete(species_2_pop_vector, zero_index_list)
                                    species_1_pop_vector_nm = np.delete(species_1_pop_vector, min_index_list)
                                    species_2_pop_vector_nm = np.delete(species_2_pop_vector, min_index_list)

                                    # now store in a dictionary to enable iterating through them
                                    vector_set = {"base": [species_1_pop_vector, species_2_pop_vector],
                                                  "nz": [species_1_pop_vector_nz, species_2_pop_vector_nz],
                                                  "nm": [species_1_pop_vector_nm, species_2_pop_vector_nm], }

                                    # D. (Two) correlation coefficients
                                    # for CCs we always collect all three types (base, _nz, _nm)
                                    for vector_choice, vector_list in vector_set.items():
                                        correlation_store[network_key][species_1_name][species_1_ball_radius][
                                            species_2_name][species_2_ball_radius][vector_choice] = \
                                            inter_species_predictions_correlation_coefficients(
                                                vector_list[0], vector_list[1])

                                    # E. Linear model
                                    # (Note that we could use curve_fit() for a more general model specification here.)
                                    # E-I. full data; E-II. non-zero predictor; E-III. non-(spec) minimum predictor.
                                    for vector_choice, vector_list in vector_set.items():
                                        if vector_choice == "nm" or self.is_record_lesser_lm:
                                            # only collect the base and NZ data for LMs if requested in plot_save para,
                                            # that is: Only E-III is collected by default.
                                            for model_type in ["lin-lin", "log-lin", "log-log"]:
                                                is_success = False
                                                is_shifted = False

                                                if model_type == "lin-lin":
                                                    use_vector = vector_list
                                                    is_success = True

                                                elif model_type == "log-lin":
                                                    if any(element < 0.0000000001 for element in vector_list[1]):
                                                        is_shifted = True
                                                        if self.is_record_lesser_lm:
                                                            # shift both vectors up
                                                            is_success = True
                                                            use_vector = [deepcopy(vector_list[0]) + minimum_fraction,
                                                                          np.log(deepcopy(vector_list[1]
                                                                                          ) + minimum_fraction)]
                                                        else:
                                                            is_success = False
                                                            use_vector = None
                                                    else:
                                                        is_success = True
                                                        use_vector = [vector_list[0], np.log(deepcopy(vector_list[1]))]

                                                elif model_type == "log-log":
                                                    if (any(element < 0.0000000001 for element in vector_list[0]) or
                                                        any(element < 0.0000000001 for element in vector_list[1])):
                                                        is_shifted = True
                                                        if self.is_record_lesser_lm:
                                                            # shift both vectors up
                                                            is_success = True
                                                            use_vector = [np.log(deepcopy(vector_list[0]
                                                                                          ) + minimum_fraction),
                                                                          np.log(deepcopy(vector_list[1]
                                                                                          ) + minimum_fraction)]
                                                        else:
                                                            is_success = False
                                                            use_vector = None
                                                    else:
                                                        is_success = True
                                                        use_vector = [np.log(deepcopy(vector_list[0])),
                                                                      np.log(deepcopy(vector_list[1]))]
                                                else:
                                                    raise Exception("Error in model choice.")

                                                # conduct the analysis and store
                                                if is_success:
                                                    # only include lesser models if specified in plot_save para
                                                    linear_model_store[network_key][species_1_name][
                                                        species_1_ball_radius][species_2_name][species_2_ball_radius][
                                                        vector_choice][model_type] = \
                                                        linear_model_report(x_val=use_vector[0], y_val=use_vector[1],
                                                                            is_record_vectors=is_record_lm_vectors,
                                                                            model_type_str=model_type,
                                                                            is_shifted=is_shifted)

        # output FIVE nested dictionaries of results
        return presence_store, similarity_store, prediction_store, correlation_store, linear_model_store


################
    def distribution_analysis(self, sub_networks, corresponding_binary, is_record_lm_vectors,
                              num_species, is_record_partition):
        # This function takes a set of sub_networks and analyses:
        #
        # - SAR (species abundance relation, i.e. how does species diversity increase with patch size)
        #       if it is possible to do so with sufficient data points after iterative sampling (multiple attempts
        #       for each) of box clusters of highly-connected patch within the sub_network.
        #
        # - Complexity distribution and primary scale for pattern formation:
        #       - Over all scales, we start with each patch and iteratively generate a minimum-complexity cluster of
        #           that scale, which is built starting at this patch. For each of these clusters, we then obtain the
        #           size-normalised complexity, and then take the mean over all the clusters at that scale. This is the
        #           basic vector complexity_range.
        #       - We calculate and report the following metrics:
        #           "raw_complexity" - the mean complexity at the greatest scale of at least one successful cluster.
        #           "raw_complexity_scale" - what was this scale?
        #
        #           "complexity_range" - mean (over all patch-generated clusters) size-normalised complexity.
        #               Range is taken over [1, max{size of at least one cluster}].
        #               [This may be plotted as C(n) vs. n using function complexity_plotting.]
        #               Thus, this value in [0,1] represents the typical normalised internal complexity when the
        #               network is organised into (potentially overlapping) clusters of this size.
        #
        #           Multiple modified versions of the change in complexity over scale are considered, obtained from
        #           examining and rescaling differences in the complexity_range vector:
        #           "difference_low"  - Difference in mean above and below this size of n.
        #                               Peak typically identifies the SMALLEST embedded cluster pattern size.
        #           "difference_raw"  - Increase in complexity from size n to n+1.
        #           "difference_high" - Increase in complexity from size n to n+1, relative to the greatest
        #                               theoretical increase by adding to a homogeneous cluster of size n.
        #                               Peak typically identifies the LARGEST embedded cluster pattern size.
        #           "difference_best" - Further dividing difference_high by size n, so that a greater num. clusters (of
        #                               smaller size) exert a proportionally greater weighting. Yields the most reliable
        #                               identifier of what a human might consider to be the size of an embedded pattern.
        #
        #           For each of the _low, _high, and _best variants, we then determine:
        #           "alignment_???" - the greatest increase of complexity relatively to a base at that scale.
        #           "primary_scale_???" - the (largest) scale that gives the greatest local alignment.
        #
        #           For continuous variables that can be averaged and compared, we calculate the following:
        #           "homogeneity_centre" - the 'centre of mass' of the increases in raw complexity over scales
        #                                  [2,raw_complexity_scale], determined from positive values of difference_raw.
        #                                  Defaults to maximum if there is no change in complexity whatsoever.
        #           "homogenity_centre_normalised" - the above, normalised over [0,1].
        #
        #
        #       - This is split into two versions:
        #           - Binary version based on community states, only calculated if a corresponding_binary matrix is
        #               passed in, as we assume sub_networks to contain population sizes rather than binary occupancies.
        #               This is conducted only for the final meta-community snapshot, and not for time-averaged
        #               versions for which we would also conduct population (rather than binary) analysis.
        #           - Population-weighted version using the sub_networks' populations, normalised for each sub_network.
        #
        # - Partition analysis (only for -all subnetwork, binary, and -final [not -average]):
        #       - We only conduct partitioning of the final network (end of simulation), looking at the binary network
        #           state of species presence/absence, and do NOT use population sizes.
        #       - Because of the more limited use, there is only a single partition report, and thus it is not
        #           indexed by the network-key in the way that the complexity report is.
        #       - Here we attempt to partition the network into clusters at different scales with minimal intra-cluster
        #           complexity and general 'box'-y structure. Then we determine the inter-cluster complexity, and
        #           calculate the partition_alignment := inter-cluster complexity * (1 - intra-cluster complexity).
        #           We then save:
        #           - The binary partition (which may be plotted as a network-property) that yields the greatest
        #             alignment by recording cluster membership as an attribute of the patch objects.
        #           - Best alignment, corresponding scale, intra- and inter-cluster complexity in 'partition_report'.
        #           - The inf, mean, and sup partitioning values (taken over all successful partitions) per scale n,
        #             in 'partition_report', which may be plotted using function partition_spectrum_plotting.

        complexity_report = {}
        partition_report = {}
        sar_report = {}
        is_complexity_analysis = self.complexity_parameters["IS_COMPLEXITY_ANALYSIS"]
        is_record_partition = is_record_partition and self.complexity_parameters["IS_PARTITION_ANALYSIS"]

        # need to treat each sub_network entirely separately
        for network_key in sub_networks.keys():
            print(f"..... complexity analysis for sub-network: {network_key}")

            current_num_patches = sub_networks[network_key]["num_patches"]
            if current_num_patches < 1:
                continue
            max_delta = current_num_patches
            num_clusters = self.complexity_parameters["NUM_CLUSTER_DRAWS"]  # how many samples we try to draw?
            cluster_per_patch = max(1, int(np.floor(num_clusters / current_num_patches)))


            #
            #------- SAR -------|
            # do we have at least three data points for reasonable size of clusters IN THIS SUB_NETWORK?
            if self.complexity_parameters["IS_SAR"]:
                sar_report = {}
                if max_delta > 2:
                    # prepare holding arrays
                    successful_clusters = np.zeros(max_delta)
                    species_diversity = np.zeros(max_delta)

                    #  iterate over cluster radius, starting at delta=1 and indexing at 0
                    for delta in range(1, max_delta + 1):
                        # iterate over initial patches
                        for i in range(current_num_patches):
                            for j in range(cluster_per_patch):
                                cluster, is_success = generate_fast_cluster(
                                    sub_network=sub_networks[network_key],
                                    size=delta,
                                    max_attempts=self.complexity_parameters["NUM_CLUSTER_DRAW_ATTEMPTS"],
                                    admissible_elements=[_ for _ in range(sub_networks[network_key]["num_patches"])],
                                    num_species=num_species,
                                    box_uniform_state="ensure_box",     # for complexity analysis (unlike partition),
                                    is_box=True,                        # PRIORITISE boxes and ignore uniformity
                                    is_uniform=False,
                                    all_elements_admissible=True,
                                    initial_patch=i,
                                    return_undersized_cluster=False,
                                    is_normalised=False,
                                )[:2]

                                if is_success:
                                    successful_clusters[delta - 1] += 1

                                    # determine total diversity in cluster
                                    species_diversity[delta - 1] += self.count_diversity(
                                        sub_network=sub_networks[network_key], cluster=cluster)
                                else:
                                    # if all NUM_CLUSTER_DRAW_ATTEMPTS starting at this patch failed, move on to next patch
                                    break

                        # normalise output arrays
                        if successful_clusters[delta - 1] > 0:
                            species_diversity[delta - 1] = species_diversity[delta - 1] / successful_clusters[delta - 1]
                        else:
                            # if you couldn't EVER find a cluster of size D, you'll not find one of size >D...
                            max_delta = delta - 1
                            break

                    #------ delta iteration ends. Now SAR analysis:
                    # prepare x-dimension array
                    x_val = np.linspace(1, max_delta, max_delta)
                    # check arrays still have sufficiently-many entries, then slice the longest non-zero vector
                    diversity_zero_index = np.where(species_diversity == 0)[0]
                    if len(diversity_zero_index) == 0:
                        sar_x_val = x_val
                        sar_y_val = species_diversity
                    else:
                        sar_x_val = x_val[0:diversity_zero_index[0]]
                        sar_y_val = species_diversity[0:diversity_zero_index[0]]

                    if len(sar_y_val) > 0:
                        # for the SAR, fitted relationship is diversity = exp(intercept) * size ^ (gradient)
                        lm_sar = linear_model_report(x_val=np.log(sar_x_val), y_val=np.log(sar_y_val),
                                                     is_record_vectors=is_record_lm_vectors,
                                                     model_type_str="log-log")
                    else:
                        lm_sar = {"is_success": 0}

                    # record SAR
                    sar_report[network_key] = {
                        "is_cluster_success": 1,
                        "lm_sar": lm_sar,
                    }
                else:
                    # set the default values
                    sar_report[network_key] = {
                        "is_cluster_success": 0,
                        "lm_sar": {},
                    }


            #
            # ----------------------------- COMPLEXITY analysis ----------------------------- #

            complexity_dict = {
                "pw": {},
                "binary": {},
            }

            complexity_dict["pw"]["network"] = sub_networks[network_key]
            complexity_dict["pw"]["normalised"] = True
            complexity_dict["pw"]["execute"] = True

            if corresponding_binary is not None:
                complexity_dict["binary"]["network"] = corresponding_binary[network_key]
                complexity_dict["binary"]["normalised"] = False
                complexity_dict["binary"]["execute"] = True
            else:
                complexity_dict["binary"]["execute"] = False

            if is_complexity_analysis:
                for base_type, base_values in complexity_dict.items():
                    # pw and (possibly) binary
                    if not base_values["execute"]:
                        continue  # skip the binary if False
                    complexity_output = {}  # sub-dictionary of results

                    # iterate over cluster radius, starting at delta=2 and indexing at 1
                    complexity_range = np.zeros(current_num_patches)  # [1,N] indexed at [0,N-1]
                    max_delta = current_num_patches
                    num_full_complexity_passes = 1  # increase for more reliable results, but scales computation time
                    # (Standard is simply =1, but you need to be aware of and expect an approximately 2-percentage
                    # point variation in the calculation of the ESTIMATED normalised_homogeneity_centre from this).

                    # store for current cluster and required information for each patch
                    delta_cluster_information = [{} for _ in range(num_full_complexity_passes)]

                    # iterate over target cluster size
                    for delta in range(2, max_delta + 1):
                        running_success = 0
                        running_complexity = 0.0

                        # iterate over parallel repeated instances of cluster generation to account for randomness
                        for repeat_instance in range(num_full_complexity_passes):

                            # iterate over each patch as the starting position
                            for i in range(current_num_patches):

                                if delta == 2:
                                    # initially, pass in an empty cluster
                                    delta_cluster_information[repeat_instance][i] = None

                                # Generate the cluster:
                                # (Pass in the N-1 size cluster generated from this patch, since the "best" N-size
                                # cluster starting from this patch would be identical to that for the first N-1
                                # elements, enabling a large efficiency saving.)
                                is_success, cluster_complexity, cluster_information = generate_fast_cluster(
                                    sub_network=base_values["network"],
                                    size=delta,
                                    max_attempts=1,
                                    admissible_elements=[_ for _ in range(sub_networks[network_key]["num_patches"])],
                                    num_species=num_species,
                                    box_uniform_state="ensure_uniform",
                                    is_box=False,
                                    is_uniform=True,
                                    all_elements_admissible=True,
                                    initial_patch=i,
                                    initial_information=delta_cluster_information[repeat_instance][i],
                                    return_undersized_cluster=False,
                                    is_normalised=base_values["normalised"],
                                )[1:]

                                if is_success:
                                    # overwrite cluster store for this parallel repeat instance and this starting patch
                                    delta_cluster_information[repeat_instance][i] = cluster_information

                                running_success += is_success
                                running_complexity += cluster_complexity  # note that this is already size-normalised

                            if running_success > 0:
                                complexity_range[delta-1] = running_complexity / running_success
                                # in doing this, we are simultaneously normalising complexity_range over:
                                #  - the number of clusters,
                                #  - AND the number of patches per cluster (for which times a given cluster may
                                #       have been multiply-counted)
                                #  - AND averaging this over the potentially multiple parallel repeat instances of
                                #       cluster generation.
                            else:
                                # if we could not find a cluster of size delta, exit the loop (for ALL repeats, as
                                # this is to do with the structure of the network, not the drawn clusters).
                                max_delta = delta - 1
                                break

                    #--- iteration over delta ends.
                    #
                    # calculate and record the eight metrics:
                    #
                    # ( Be aware that there is some variation because of randomness in the cluster building,
                    #   which is conducted separately - with different cluster generation instances - between _pw and
                    #   _binary, so results will always differ slightly between runs and even between _binary and _pw)

                    complexity_output["raw_complexity"] = complexity_range[max_delta-1]
                    complexity_output["raw_complexity_scale"] = max_delta

                    # primary scale and alignment of local and global variations of complexity difference:
                    if max_delta > 2:

                        # "homogeneity centre" is the more useful as a continuous value to output and weight,
                        # whilst scale is more for analysing and understanding a particular system.

                        difference_high = np.zeros(max_delta) # index m=0, ..., max_delta-1 (leave [0:1] empty)
                        difference_low = np.zeros(max_delta)
                        difference_best = np.zeros(max_delta)
                        difference_raw = np.zeros(max_delta)

                        for j in range(2, max_delta):
                            # We look at three ways of measuring changes in complexity from size n to n+1 clusters:
                            #
                            # difference_low (a.k.a. global difference) looks at difference in mean above and below
                            # this size of n. Peak typically identifies the SMALLEST embedded cluster pattern size.
                            difference_low[j] = np.mean(complexity_range[j:]) - np.mean(complexity_range[1:j])

                            # difference_high (a.k.a. local difference) looks at the increase in complexity from size
                            # n to size n+1, relative to the greatest theoretical increase by adding to a homogeneous
                            # cluster of size n.
                            # This is because disrupting a fully-homogeneous cluster would have a much greater impact
                            # on a smaller cluster than on a larger cluster, so we need to account for that.
                            # Peak typically identifies the LARGEST embedded cluster pattern size.
                            difference_high[j] = (complexity_range[j] - complexity_range[j - 1]) * (
                                    (j + 1) ** 2 - np.mod((j + 1), 2)) / (4.0 * j)

                            # further dividing this by size n, so that a greater number of clusters (of smaller size)
                            # have a proportionally greater weighting, gives difference_best, which we take as the most
                            # reliable identifier of what a human might consider to be the size of an embedded pattern.
                            # [This division returns the ORDER of the difference_ to be based on the size-normalised
                            # complexity_range in [0,1], rather than scaled by an order of size (j) as above.
                            # Thus, together with the relative-to-greatest-increase, we essentially have a correction
                            # that accounts for the bias toward relatively larger complexity increases at small scales,
                            # while maintaining the correct order of magnitude as we survey across all scales.]
                            difference_best[j] = (complexity_range[j] - complexity_range[j - 1]) * (
                                    (j + 1) ** 2 - np.mod((j + 1), 2)) / (4.0 * j ** 2.0)

                            # for use in a new attempt at the patterning centre of mass:
                            difference_raw[j] = complexity_range[j] - complexity_range[j - 1]

                            # Why do other methods sometimes fail?
                            # Partitioning:
                            #   - Fundamentally unsuitable to identify patterns at size [N/2, N-1].
                            #   - Typically fails to embedded patterns of clusters within a larger structure, usually
                            #       seeing higher-level patterning that takes the highly-homogeneous wrapping around the
                            #       embedded clusters as one large cluster in the partition.
                            #   - Not predictable as the signal may be very weak if the pattern is not totally regular.
                            #
                            # Looking at max(complexity_range) is unreliable where there are embedded clusters of
                            #   multiple sizes, as it will sometimes identify the larger (but not largest) embedded
                            #   cluster, as sampling larger may minimise the possibility of homogeneous clusters.

                        # now seek the greatest values of each:
                        alignment_low = np.max(difference_low)
                        alignment_best = np.max(difference_best)
                        alignment_high = np.max(difference_high)
                        complexity_range_trim = complexity_range[0:max_delta]  # need if max_delta < current_num_patches


                        ## TODO Need to be clear on the reliability and usefulness of SAR, abundance, and all the
                        ## TODO other correlation and size metrics that I have added in. WHAT IS IT AND HOW TO USE IT?
                        # and the LARGEST scale at which this alignment is achieved:
                        primary_scale_low = int(np.where(difference_low == alignment_low)[0][-1])
                        primary_scale_best = int(np.where(difference_best == alignment_best)[0][-1])
                        primary_scale_high = int(np.where(difference_high == alignment_high)[0][-1])
                        # use [0] to extract array from tuple, [-1] to obtain final value, cast as int() to convert
                        # from np.int64 so result is printable.
                        #

                        if np.mean(complexity_range) != 0.0:
                            # rescale global alignment (low) when reporting relative clean-ness of left/right gathering
                            alignment_low /= np.mean(complexity_range)

                        complexity_output["primary_scale_low"] = primary_scale_low
                        complexity_output["alignment_low"] = alignment_low
                        complexity_output["primary_scale_best"] = primary_scale_best
                        complexity_output["alignment_best"] = alignment_best
                        complexity_output["primary_scale_high"] = primary_scale_high
                        complexity_output["alignment_high"] = alignment_high
                        complexity_output["complexity_range"] = complexity_range_trim
                        complexity_output["difference_low"] = difference_low
                        complexity_output["difference_best"] = difference_best
                        complexity_output["difference_high"] = difference_high

                        # centre of complexity (analogous to centre of mass, for complexity over scales)
                        sigma = 0.0
                        un_norm_sigma_weighted = 0.0
                        for k in range(2, max_delta):  # so k=2, ..., N-1
                            if difference_raw[k] > 0.0:
                                # only increase
                                sigma += difference_raw[k]
                                un_norm_sigma_weighted += k * difference_raw[k]

                        complexity_output["is_complexity_graphical"] = True  # identifier flag for plotting function
                        if sigma > 0.0:

                            # We use "increases in _raw (normalised) complexity", and determine the centre of
                            # mass of this over scale.
                            # Thus, we are essentially obtaining a CoM of patterning scales, with the strength of
                            # patterning at a given scale being detected as we break out of that scale and observe
                            # disruption (i.e. a relative increase in complexity over these scales) at the scale above.
                            # This can be employed all the way up to scale max_delta - 1, and if no complexity is ever
                            # detected then we assume a default patterning centre at full scale (max_delta).
                            #
                            # Note that this method was required because if we simply looked at complexity directly,
                            # then patterning at cluster size M would mean both particularly low complexity at scale M
                            # and particularly high complexity at scale M+1, meaning that these signals would obscure
                            # each other to some extent.
                            #
                            homogeneity_centre = un_norm_sigma_weighted / sigma
                        else:
                            # If zero complexity, default to full system size
                            homogeneity_centre = max_delta

                        complexity_output["homogeneity_centre"] = homogeneity_centre
                        homogeneity_centre_normalised = (homogeneity_centre - 2) / (max_delta - 2)
                        # note that denominator is N-2 (not N-3) as although sigma only counts up to k=N-1, the zero
                        # complexity difference case allows the non-normalised centre to be between 2 and N overall.
                        complexity_output["homogeneity_centre_normalised"] = homogeneity_centre_normalised

                    base_values[f"complexity_{network_key}_{base_type}"] = complexity_output
                complexity_report[network_key] = complexity_dict  # save  results, identified by network key (0, 1, all)

            #
            # ----------------------------- PARTITION analysis ----------------------------- #

            if network_key == "all" and corresponding_binary is not None and is_record_partition and max_delta > 2:
                # for binary state interpretations of the full ('all') network only, we conduct a partition analysis
                # and output the best partitioning scale and the range of partitioning alignments (to plot over scale
                # if desired)

                num_reg_partitions = self.complexity_parameters["NUM_REG_PARTITIONS"]
                num_evo_partitions = self.complexity_parameters["NUM_EVO_PARTITIONS"]
                partition_success_threshold = self.complexity_parameters["PARTITION_SUCCESS_THRESHOLD"]
                network = corresponding_binary[network_key]
                best_partition_alignment = 0.0
                best_partition_scale = 0.0
                best_partition_intra_complexity = 0.0
                best_partition_inter_complexity = 0.0

                # partition needs to include at least two clusters - so max size is half the network:
                max_part_delta = int((max_delta + 1) / 2)
                # [ inf / mean / sup, :] # partitioning value distribution across ALL partitions:
                partition_array = np.zeros([3, max_part_delta])
                max_comp_binary_lookup = None

                # iterate over cluster radius, starting at delta=2 and indexing at 1:
                for delta in range(2, max_part_delta):
                    running_success = 0

                    # iterate over multiple attempts to draw successful partitions overall
                    for i in range(num_reg_partitions + num_evo_partitions):
                        if i < num_reg_partitions:
                            # draw some partitions in the regular way, stepping over the starting patches
                            initial_patch = i * int(current_num_patches / num_reg_partitions)
                            is_evo = False
                        else:
                            # draw some partitions using the evolutionary method
                            initial_patch = None
                            is_evo = True

                        (partition, partition_lookup, is_partition_success, partition_intra_complexity
                         ) = draw_partition(sub_network=network, size=delta,
                                            num_species=num_species, is_normalised=False,
                                            partition_success_threshold=partition_success_threshold,
                                            initial_patch=initial_patch,
                                            is_evo=is_evo
                                            )
                        running_success += is_partition_success

                        # We require at least half the elements to have been placed in clusters of the desired
                        # size for the partition to be acceptable:
                        if is_partition_success:
                            intra_complexity = np.mean(partition_intra_complexity)
                            inter_complexity = partition_analysis(sub_network=network,
                                                                  partition=partition,
                                                                  partition_lookup=partition_lookup,
                                                                  num_species=num_species,
                                                                  is_normalised=False)[1]

                            # calculate the partitioning value:
                            partition_alignment = inter_complexity * (1.0 - intra_complexity)

                            # then update the partitioning values range for this delta
                            partition_array = distribution_recorder(partition_array, partition_alignment, delta - 1)

                            # Record binary partition with sup value (over all delta) from 'all' subnetwork
                            if partition_alignment >= best_partition_alignment:
                                # note that this will overwrite if precisely occurs at larger delta
                                max_comp_binary_lookup = deepcopy(partition_lookup)
                                best_partition_alignment = partition_alignment
                                best_partition_scale = delta
                                best_partition_intra_complexity = intra_complexity
                                best_partition_inter_complexity = inter_complexity

                    if running_success == 0:
                        # no successful partitions at the required delta.
                        break
                    else:
                        # note that we do not break if this fails, because in disconnected networks it may become
                        # possible to partition properly at a larger delta (since there will be no "spillover" of
                        # isolated patches not assigned to large enough clusters in the partition).
                        #
                        # normalise running sums [1, :] to obtain mean values over set of partitions at this delta:
                        partition_array[1, delta - 1] = partition_array[1, delta - 1] / running_success

                partition_report = {
                    "best_partition_alignment": best_partition_alignment,
                    "best_partition_scale": best_partition_scale,
                    "best_partition_intra_complexity": best_partition_intra_complexity,
                    "best_partition_inter_complexity": best_partition_inter_complexity,
                    "is_partition_graphical": True,  # flag for the plotting functions to find this
                    "partition_array": partition_array,
                }
                if max_comp_binary_lookup is not None:
                    # Highest-complexity binary partition from the 'all' subnetwork is recorded
                    for patch in self.patch_list:
                        patch.partition_code = int(max_comp_binary_lookup[patch.number])

        return sar_report, complexity_report, partition_report


    #################################################################################################################
    #################################################################################################################

    def count_diversity(self, sub_network, cluster):
        # count the number of species present in the population array of this sub_network, whose relatively-nth patches
        # are indexed by the list "cluster" - cluster does NOT contain inherent patch numbers (unless the sub_network
        # is 'all' and zero patches have been deleted.)
        found_species_set = set()
        for patch_index in cluster:
            population_vector = sub_network["population_arrays"][0][patch_index, :]
            for possible_species_index in range(len(population_vector)):
                this_species_min = self.species_set["list"][possible_species_index].minimum_population_size
                if population_vector[possible_species_index] > this_species_min:
                    found_species_set.add(possible_species_index)
        diversity = len(found_species_set)
        return diversity

    def generate_sub_networks(self, population_array, patch_habitat, habitat_type_nums):
        # For each subnetwork
        # 	– Determine the adjacency matrix
        #   – Determine the vectors of radius-1 and radius-2 population sizes
        # 	– Determine the network-normalised (by radius-specific local maximum) population vectors
        #   - Determine the list of neighbours of each patch - IN TERMS OF THE SUB-NETWORK INDEX

        # produce habitat subnetworks first - including adjacency arrays (store them in dict with same network keys)
        sub_networks = {}
        sub_network_list = [x for x in habitat_type_nums]
        sub_network_list.append('all')  # note that if there is just one habitat type, we still generate two
        # sub-networks and conduct any subsequent analysis twice.
        #
        # With two different sample sets for the cluster generation this could lead to slightly different results.

        for network_key in sub_network_list:
            # need adjacency matrix and population array
            temp_num_patches = len(self.current_patch_list)
            temp_adjacency = deepcopy(self.patch_adjacency_matrix)
            temp_population = deepcopy(population_array)
            temp_patch_habitat = deepcopy(patch_habitat)

            # if restricting to a single-habitat sub-network, iterate to eliminate unwanted rows and columns
            if network_key != 'all':
                is_pass = False
                while temp_num_patches > 0 and not is_pass:
                    is_pass = True
                    for temp_patch_index in range(temp_num_patches):
                        if temp_patch_habitat[temp_patch_index] != network_key:
                            # remove
                            temp_patch_habitat.pop(temp_patch_index)
                            temp_population = np.delete(temp_population, temp_patch_index, axis=0)
                            temp_adjacency = np.delete(temp_adjacency, temp_patch_index, axis=0)
                            temp_adjacency = np.delete(temp_adjacency, temp_patch_index, axis=1)
                            # failed to cycle uninterrupted
                            is_pass = False
                            temp_num_patches -= 1
                            break

            # check for non-zero size of sub-network:
            if temp_num_patches > 0:
                current_num_species = np.shape(temp_population)[1]
                # now generate the radius-averaged population vectors for each species in this habitat sub-network
                radius_one_population_array = np.zeros(np.shape(temp_population))
                radius_two_population_array = np.zeros(np.shape(temp_population))
                for temp_patch_index in range(temp_num_patches):
                    for ball_radius in range(1, 3):
                        if ball_radius == 1:
                            # ball (radius 1)
                            ball_patch_indices = list(np.where(temp_adjacency[temp_patch_index, :] != 0)[0])
                            ball_size = len(ball_patch_indices)
                        elif ball_radius == 2:
                            # ball (radius 2)
                            composite_adjacency = np.matmul(temp_adjacency, temp_adjacency)
                            ball_patch_indices = list(np.where(composite_adjacency[temp_patch_index, :] != 0)[0])
                            ball_size = len(ball_patch_indices)
                        else:
                            raise Exception("Invalid ball radius.")
                        # now iterate over each species and take the average population over the elements of the ball
                        for species_index in range(current_num_species):
                            ball_population = 0.0
                            for ball_index in ball_patch_indices:
                                ball_population += temp_population[ball_index, species_index]
                            if ball_radius == 1:
                                radius_one_population_array[
                                    temp_patch_index, species_index] = ball_population / ball_size
                            elif ball_radius == 2:
                                radius_two_population_array[
                                    temp_patch_index, species_index] = ball_population / ball_size
                            else:
                                raise Exception("Invalid ball radius.")

                # For each radius, identify max local population for each species and create normalised pop. matrix:
                population_array_dict = {
                    0: temp_population,
                    1: radius_one_population_array,
                    2: radius_two_population_array,
                }
                normalised_pop_array_dict = {}
                for ball_radius in range(3):
                    normalised_pop_array = np.zeros(np.shape(population_array_dict[ball_radius]))
                    for species_index in range(np.shape(population_array_dict[ball_radius])[1]):
                        species_max_population = np.max(population_array_dict[ball_radius][:, species_index])
                        if species_max_population > 0.0:
                            normalised_pop_array[:, species_index] = population_array_dict[ball_radius][
                                                                     :, species_index] / species_max_population
                    normalised_pop_array_dict[ball_radius] = deepcopy(normalised_pop_array)


                # generate a dictionary of sub-network relative STRICT neighbour indices (i.e. not including self)
                temp_neighbours = {}
                for host_index in range(temp_num_patches):
                    host_list = []
                    for neighbour_index in range(temp_num_patches):
                        if neighbour_index != host_index:
                            if temp_adjacency[host_index, neighbour_index
                            ] != 0 or temp_adjacency[neighbour_index, host_index] != 0:
                                host_list.append(neighbour_index)
                        temp_neighbours[host_index] = host_list

                # now store the single-habitat subnetwork
                sub_networks[network_key] = deepcopy({
                    "num_patches": temp_num_patches,
                    "max_actual_population": [np.max(temp_population[:, _]) for _ in range(current_num_species)],
                    "mean_actual_population": [np.mean(temp_population[:, _]) for _ in range(current_num_species)],
                    "population_arrays": population_array_dict,  # vectors of population averaged over radius 0, 1, 2
                    "normalised_population_arrays": normalised_pop_array_dict,  #  contains vectors of the subnetwork's
                    # population aggregated over radius 0, 1, 2, and THEN normalised IN EACH CASE (rather than before).
                    "adjacency_array": temp_adjacency,
                    "neighbour_dict": temp_neighbours,
                })
            else:
                sub_networks[network_key] = {"num_patches": 0}
        return sub_networks

def distribution_recorder(input_array, update_value, array_index):
    # use this to update the 3xN array holding min, running_sum, max values over a distribution and for the range N
    input_array[0, array_index] = min(float(input_array[0, array_index]), update_value)
    input_array[1, array_index] += update_value  # running total - will need normalised
    input_array[2, array_index] = max(float(input_array[2, array_index]), update_value)
    return input_array
