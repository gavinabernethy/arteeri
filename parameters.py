from parameters_species_repository import *

meta_para = {
    "IS_NEW_PROGRAM": True,  # if False, repeats a previous simulation as specified in the following two lines.
    "REPEAT_PROGRAM_CODE": None,  # what is the simulation number to be repeated?
    "REPEAT_PROGRAM_PATH": None,  # what is the output path of the simulation to be repeated? We need to know where to
    # find their meta_data and parameter files in the results/sub_folder/folder structure.
    "NUM_REPEATS": 1,  # how many simulations should be executed with the current parameter set?
    "IS_RUN_SAMPLE_SPATIAL_DATA_FIRST": True,  # should we execute sample_spatial_data() before running the batch set?
    # if false then we will try to load the SPATIAL_TEST_SET below. So if you want to do several batches with the same
    # spatial set then generate it separately by executing sample_spatial_data.py then run the batches with this FALSE.
    # Note that if TRUE then any existing data will be overwritten and new adjacency sets will need to be generated
    # regardless of the save/load variables parameters.
}

master_para = {
"main_para":
        {
            # ---------- CONTROL PARAMETERS: ---------- #
            "IS_EXECUTION": True,  # if False then we init Simulation_obj but do not execute .full_simulation()
            "IS_SIMULATION": False,  # if False we skip .species_pathing() and .simulation() with the time loop.
            "NUM_TRANSIENT_STEPS": 100,
            "NUM_RECORD_STEPS": 100,
            "NUM_PATCHES": 100,
            # ----------------------------------------- #

            "MODEL_TIME_TYPE": "discrete",  # continuous ODEs ('continuous') or discrete maps ('discrete')?
            "EULER_STEP": 0.1,  # ONLY used if continuous - solve ODEs by Euler method
            "STEPS_TO_DAYS": 1,  # ratio (be aware that this affects how often temporal functions are updated!)

            "ECO_PRIORITIES": {0: {'foraging', 'direct_impact', 'growth', 'dispersal'}, 1: {}, 2: {}, 3: {}},
            # What is the order or concurrence in which foraging (predation), growth (reproduction and mortality),
            # direct impact, and dispersal should be resolved?

            "MAX_CENTRALITY_MEASURE": 10,  # Max amount of NxN matrix multiplication when determining patch.centrality
            "ASSUMED_MAX_PATH_LENGTH": 3,  # used for shortcuts in rebuilding paths AND multiplying adjacency matrix.
            # THIS VALUE NEEDS TO BE AT LEAST EQUAL TO THE MAXIMUM MAX_DISPERSAL_PATH_LENGTH ACROSS ALL SPECIES.
            # and IF YOU CHANGE THIS then "IS_LOAD_ADJ_VARIABLES" BELOW MUST BE "FALSE" AS WE NEED TO REBUILD THEM.
            #
            # Note that saving the adjacency variables does seem to be extremely slow in DEBUG mode.
            "IS_SAVE_ADJ_VARIABLES": False,  # Save patch.stepping_stone_list,.species_movement_scores,.adjacency_lists?
            "IS_LOAD_ADJ_VARIABLES": False,  # Load patch.stepping_stone_list,.species_movement_scores,.adjacency_lists?

            # ------------- Generation data - needs to be set before spatial habitat generation ------------- #
            "SPECIES_TYPES": {
                # This is the broader dictionary of what types of species are "known" to the system, even if they do
                # not actually feature in the simulation at the beginning (or at all!).
                # Key (index) must be non-negative integers without gaps, and the value must be a recognised species
                # name loaded (below) from the parameters_species_repository.py:
                0: "test",
            },  # key numbering must remain consistent with column ordering of the loaded arrays

            "HABITAT_TYPES": {
                # Key (indexing) must be non-negative integers without gaps. Value can be any given name.
                0: 'habitat_type_0',
                1: 'habitat_type_1',
            },
            "GENERATED_SPEC": {
                #
                # NOTE THAT IF YOU WISH TO CHANGE THESE YOU MUST RE-RUN SPATIAL HABITAT GENERATION BEFORE MAIN.PY
                #
                "FEEDING": {
                    "IS_SPECIES_SCORES_SPECIFIED": True,  # if false, then randomly generated from the uniform
                    # distribution over [MIN_SCORE, MAX_SCORE]
                    "MIN_SCORE": None,
                    "MAX_SCORE": None,
                    # specify habitat scores for generation
                    # If used, this needs to have keys from 0, ...,  total_possible_habitats, indexing lists with
                    # length equal to the total possible number of scores (i.e. the number of species)
                    "HABITAT_SCORES": {0: [1.0],
                                       1: [1.0]},
                },
                "TRAVERSAL": {
                    "IS_SPECIES_SCORES_SPECIFIED": True,  # if false, then randomly generated from the uniform
                    # distribution over [MIN_SCORE, MAX_SCORE]
                    "MIN_SCORE": None,
                    "MAX_SCORE": None,
                    "HABITAT_SCORES": {0: [1.0],
                                       1: [1.0],},
                },
            },

            # --- Initial choice of the above species and habitats that should actually be present at the start --- #

            # Now indicate which species from the "SPECIES_TYPES" keys that you want to be present at the beginning.
            "INITIAL_SPECIES_SET": {0},  # each must exist as a key in the types dictionary, ordering not needed

            # Similarly, indicate which habitats from the HABITAT_TYPES dictionary you want to actually be used in the
            # initial generation process. (For example, you might exclude a habitat type here if it is intended to be
            # only introduced by a later perturbation.)
            # THIS ALSO NEEDS TO BE SET BEFORE SPATIAL HABITAT GENERATION!
            "INITIAL_HABITAT_SET": {0, 1},   # each must be present in the types dictionary, ordering not needed

            # if the following is None then probabilities are treated as uniform when combined with auto-correlation
            "INITIAL_HABITAT_BASE_PROBABILITIES": None,  # this should be a vector of length equal the TOTAL set of
            # habitats - NOT just those included in the initial set (they should be assigned probability 0.0).

            # do we load the hurst module and attempt to calculate Hurst exponents?
            "IS_CALCULATE_HURST": False,

            "IS_NETWORK_DISTRIBUTION_ANALYSIS": True,
            # If true, conduct a suite of population distribution and community state spatial distribution analyses.
            # Including:
            # - inter-species relationships (presence, similarity, prediction, correlation, linear model)
            # - shannon entropy of the biodiversity distribution and of the community state distribution
            # - network analysis: state probability, community distance, species presence / AC / population analytics
            # - complexity analysis
            # - SAR (species-area relationship)
            # - partition analysis
            # - species rank-abundance

            # When conducting distance metric, network and complexity analyses that include linear regressions, do we
            # record the vectors of values, to reconstruct the raw data scatter plots against the fitted models later?
            "IS_RECORD_METRICS_LM_VECTORS": False,

            # Parameters for conducting the complexity analysis - a set of features designed to quantify the complexity
            # of the spatial patterns and the scales at which these occur in the spatial network.
            # These are not required for typical population-dynamics studies, but are of interest from a complex
            # networks and fundamental mathematical perspective.
            # (Increasing the parameters can rapidly become computationally-expensive).
            "COMPLEXITY_ANALYSIS": {
                # analysis toggles:
                "IS_INTER_SPECIES_PREDICTIONS": False,
                "IS_NETWORK_ANALYSIS": False,  # includes Shannon entropy
                "IS_SRA": False,

                # for SAR:
                "IS_SAR": False,
                "NUM_CLUSTER_DRAWS": 100,  # how many samples do we try to draw for each delta?
                "NUM_CLUSTER_DRAW_ATTEMPTS": 20,  # how many attempts to draw each sample (may fail if disconnected)?
                #
                # for complexity:
                "IS_COMPLEXITY_ANALYSIS": True,  # toggle complexity analysis (determine resolution for max complexity)
                #
                # for partition:
                "IS_PARTITION_ANALYSIS": False,  # toggle partition analysis (draw best partition)
                "NUM_EVO_PARTITIONS": 10,
                "NUM_REG_PARTITIONS": 10,
                "PARTITION_SUCCESS_THRESHOLD": 0.8,  # what fraction (of the max possible) patches must be in clusters
                    # of precisely the required size, for the partition to be considered a success?
            },
        },
    "graph_para":
        {
            # This set of parameters is accessed during the execution of sample_spatial_data.py for generating
            # the spatial network files that are then used in the simulation.
            "SPATIAL_TEST_SET": 1,  # a unique ID if you want to save this spatial network arrangement.
            "SPATIAL_DESCRIPTION": "arteeri_01",  # this is a free-text name you can give to the spatial network.
            #
            # Network topology:
            "GRAPH_TYPE": "cliquey_network", # choices are: "manual", "lattice", "line", "ring", "star",
            #  "random", "small_world", "scale_free", "cluster", "erdos_renyi_random", "balanced_tree",
            # "power_law_tree", "cliquey_network", "rgg"
            #
            # Drawing the visual layout of the network (note the only simulation impact that take any account of the
            # patch.position are "IS_LATTICE_WRAPPED" and the cluster type "position_box"):
            "GRAPH_LAYOUT": "cliquey_network",
            #  choices are:
            #  "grid", "tree", "space_filling_curve, "spiral", "cliquey_network", "ring", "star", "rgg"

            "ADJACENCY_MANUAL_SPEC": None,  # should be None if we want to generate the patch adjacency matrix by
            # other means, and a list (length = num_patches) of lists (length = num_patches) if we want to use it.

            "MINIMUM_CONNECTED_SUBGRAPH_SIZE": 1, # if >1, this connects clusters until the largest cluster is at
            # least this large. If equal to num_patches, this ensures that the whole graph is connected, whilst
            # attempting to respect the relative positioning of patches in order to preserve the graph_type topology
            # as best possible.

            "LATTICE_GRAPH_CONNECTIVITY": 0.75,
            "IS_LATTICE_INCLUDE_DIAGONALS": False,
            "IS_LATTICE_WRAPPED": True,  # should only be used for GRAPH_TYPE 'lattice' and GRAPH_LAYOUT 'grid'.
            "RANDOM_GRAPH_CONNECTIVITY": None,
            "SMALL_WORLD_NUM_NEIGHBOURS": None,  # if num_patches > 2, this need to be at least 2 or graph fails
            "SMALL_WORLD_SHORTCUT_PROBABILITY": None,
            "CLUSTER_NUM_NEIGHBOURS": None,
            "CLUSTER_PROBABILITY": None,
            "TREE_BRANCHING": 3,  # for balanced_tree
            "TREE_POWER": None,  # for power_law_tree
            "RGG_RADIUS": 0.2,  # for RGG networks

            # Cliquey Network options:
            "CLIQUE_PARA": {
                "CLIQUE_SPECIFICATION": {  # size : relative frequency
                  7: 0.3,
                  17: 0.4,
                  44: 0.3,
                },
                "IS_HABITAT_CLIQUE": True,
                # if false, patch habitats assigned by base probability.
                # if true cliques will have uniform habitat type, by the clique_habitats dictionary below if not None,
                # or else by the base probability.
                #
                "CLIQUE_HABITATS": {  # None, or size : bound habitat type
                    7: 0,
                    17: 1,
                    44: 0,
                },
                "ADJACENCY_TYPE": "habitat_based",   # "habitat_based" or "clique_based"
                # if "clique_based", these are just floating numbers.
                # else if "habitat_based" then they should each be dictionaries, with keys being the habitat types,
                # and each value being a list of floats with length equalling the number of habitats.
                "WITHIN_CLIQUE_PROBABILITY": {  # from: [to]
                  0: [1, 0],
                  1: [0, 1],
                },
                "BETWEEN_CLIQUE_PROBABILITY": {  # from: [to]
                  0: [0, 0],
                  1: [0, 0],
                },
                "IS_ENSURE_CLIQUES_CONNECTED": True,  # ensure link b/w each clique pair (with either adj. method)?
            },

            # do we swap habitat types to something else? [this applies after habitat generation, FOR ANY METHOD]
            "HABITAT_NOISE": 0.0,

            # Determine habitat type:
            "IS_HABITAT_PROBABILITY_REBALANCED": True,  # are habitat probabilities sequentially biased to recover?
            "HABITAT_TYPE_MANUAL_ALL_SPEC": None, # should be None if we want to generate habitats by probability,
                # otherwise a list of the habitat nums
            "HABITAT_SPATIAL_AUTO_CORRELATION": 0.0,  # in range [-1, 1]
            "HABITAT_TYPE_MANUAL_OVERWRITE": None,  # set this to None or empty dict, unless you want
            # to manually specify the habitat types of only certain patches in an otherwise randomly-generated system.
            # If you want to specify ALL patches then use the MANUAL_ALL_SPEC option instead.

            "IS_HABITAT_CLUSTERS": False,  # if True, we assign the habitats by sequentially looking for clusters and
            # assigning them all the same habitat type. If True, then all else ignored except following two options...
            "HABITAT_CLUSTER_SIZE": None,  # if IS_HABITAT_CLUSTERS, then what size of clusters should be drawn?
                # This should be either a single value for all clusters to be the same, or a list of the desired cluster
                # sizes to be sequentially alternated through. If IS_CHESS_BIND_HABITAT_TO_CLUSTER_SIZE then this needs
                # to be the same length as the number of habitats at generation. Otherwise, this is not bound to
                # specific habitat types, so simply list the range of same-habitat sizes desired and each cluster is
                # assigned a habitat type to minimise overlapping boundaries.
            "HABITAT_CLUSTER_TYPE_STR": "chess_box",  # cluster topology (box, star, chain, random, disconnected).
            # But also select "chess_box" to use "box" but with constraints to resemble a chess board. Note that this
            # has limited effectiveness if used in conjunction with different cluster sizes, so most effective if
            # content with a single cluster size across all habitat types.
            "IS_CHESS_BIND_HABITAT_TO_SIZE": False,  # if True then HABITAT_CLUSTER_TYPE_STR needs to be "chess_box" and
            # HABITAT_CLUSTER_SIZE needs to be a list of length equal to the size of "main_para"["INITIAL_HABITAT_SET"].
            # If True, you cycle through the habitat types and for each try to draw a cluster in the chessboard of the
            # corresponding size and assign it.
            # Set to FALSE if not a chess-board design or just one cluster size chosen, or is a chessboard with multiple
            # cluster sizes - but you do not want to swap habitat types to minimise overlap.
            #
            # Patch size (scales the carrying capacity for all local populations):
            "SIZE_PARA": {
                "PATCH_PROPERTY_RULE": "auto_correlation",  # 'manual', 'random_uniform', 'random_normal',
                    # 'habitat_normal', 'clique_normal', 'balanced_tree_self_similar', 'auto_correlation', 'gradient'
                "PATCH_PROPERTY_MANUAL_SPEC": None,
                "MIN_VALUE": 1.0,  # should not actually be set to 0, as a size=0 patch causes all kinds of errors
                "MAX_VALUE": 1.0,
                "PATCH_PROPERTY_NORMAL_MEAN": 0.5,
                "PATCH_PROPERTY_NORMAL_SD": 0.1,
                "HABITAT_NORMAL_DICT": {  # used if option is 'habitat_normal'
                    0: {"mean": 1.0, "sd": 0.0},
                    1: {"mean": 1.0, "sd": 0.0},
                },
                "CLIQUE_NORMAL_DICT": {},  # used if option is 'clique_normal'
                "TREE_INITIAL_PATCH_VALUE": 0.0,  # used if option is 'balanced_tree_self_similar'
                "TREE_SS_RATIO": 0.0,  # used if option is 'balanced_tree_self_similar'
                "SPATIAL_AUTO_CORRELATION": -1.0,  # in range [-1, 1]  (used if option is 'auto_correlation')
                "GRADIENT_FLUCTUATION": 0.3,  # used if option is 'gradient'
                "GRADIENT_AXIS": "x",  # 'x' or 'y' or 'x+y' (used if option is 'gradient')
            },
            "PATCH_SIZE_VISUAL_OVERWRITE": None,  # if None, use actual patch size for drawing in create_patches_plot.

            # Patch quality (scales the reproductive rate (r-parameter) for all local populations):
            "QUALITY_PARA": {
                "PATCH_PROPERTY_RULE": "random_normal",  # 'manual', 'random_uniform', 'random_normal',
                    # 'habitat_normal', 'clique_normal', 'balanced_tree_self_similar', 'auto_correlation', 'gradient'
                "PATCH_PROPERTY_MANUAL_SPEC": None,
                "MIN_VALUE": 1.0,  # should not actually be set to 0, as a quality=0 patch causes all kinds of errors
                "MAX_VALUE": 1.0,
                "PATCH_PROPERTY_NORMAL_MEAN": 1.0,
                "PATCH_PROPERTY_NORMAL_SD": 0.0,
                "HABITAT_NORMAL_DICT": {  # this can enable habitat-specific normal distributions of patch Quality
                    0: {"mean": 1.0, "sd": 0.0},
                    1: {"mean": 1.0, "sd": 0.0},
                },
                "CLIQUE_NORMAL_DICT": {},  # this can enable clique-specific normal distributions of patch Quality
                "TREE_INITIAL_PATCH_VALUE": 0.0,
                "TREE_SS_RATIO": 0.0,
                "SPATIAL_AUTO_CORRELATION": 0.0,  # in range [-1, 1]
                "GRADIENT_FLUCTUATION": 0.0,
                "GRADIENT_AXIS": "x+y",  # 'x' or 'y' or 'x+y'
            },

            "IS_ENVIRONMENT_NATURAL_RESTORATION": False,  # is there a tendency to return to certain characteristics?
            # If so, that is governed by these settings:
            "RESTORATION_PARA": {
                "IS_QUALITY_CHANGE": False,  # does restoration include a tendency toward some value of patch quality?
                "QUALITY_CHANGE_PROBABILITY": 0.0,  # if so, what is the probability of quality change?
                "QUALITY_CHANGE_SCALE": 0.1,  # should be in range (0, 1] - how much do we move towards the target?
                "QUALITY_DESIRED": 0.0,  # what is the target quality?
                "IS_HABITAT_CHANGE": False,  # does restoration include a tendency to revert to particular habitat?
                "HABITAT_CHANGE_PROBABILITY": None,  # if so, what is the probability of habitat change?
                "HABITAT_TYPE_NUM_DESIRED": None,  # what is the target habitat type?
            },
        },
    "plot_save_para":
        {
            "IS_ALLOW_FILE_CREATION": True,  # prevents creation of any files for running on remote clusters
            "IS_SUB_FOLDERS": False,  # do we nest the results folders in sub-folders?
            "SUB_FOLDER_CAPACITY": 3,  # if so, what should the maximum capacity of these be?
            "IS_PRINT_KEY_OUTPUTS_TO_CONSOLE": True,  # prints final and average local populations to console
            "IS_PRINT_DISTANCE_METRICS_TO_CONSOLE": True,  # inc. JSON.dumps() of species and community dist. analysis
            "IS_SAVE": True,  # do you allow saving ANY data files?
            "IS_PLOT": False,  # do you allow plotting ANY final graphs? Must be enabled to save any specified below:
            "IS_PLOT_DISTANCE_METRICS_LM": False,  # Do you plot the distance-metric linear models (with
            # scatter plots of the base data, IF COLLECTED - see option in main_para)?
            "IS_PLOT_COMPLEXITY": False,  # Do you plot the complexity power laws?
            "IS_RECORD_AND_PLOT_LESSER_LM": False,  # if True, then also attempt to fit, store, and then plot _base,
            # _nz, and shifted (less reliable) fitted linear models for inter_species_predictions.
            "PLOT_INIT_NETWORK": True,  # do we plot the initial network before the simulation (before species pathing)?
            "MANUAL_SPATIAL_NETWORK_SAVE_STEPS": [],  # LIST of integer steps during which to plot the spatial network:
            # - include 0 to plot early state of the network (AFTER first step 0 iterates) before patch perturbations;
            # - include -1 to plot the initialised system before ANY steps or perturbations executed whatsoever,
            # including the initial distributions of the species populations.
            #
            # Data control options (requires IS_SAVE to be true):
            "IS_SAVE_LOCAL_POP_HISTORY_CSV": False,  # produce individual .csv file with only the core time series
            # (population size, internal change, dispersal in and out) for each local_pop object.
            "IS_SAVE_SYSTEM_STATE_DATA": False,  # produce JSON of system state, including, for example, histories of
            # perturbation, biodiversity, and the mean and s.d. of quality and size of patches present at that time in
            # the network, and the full set of network distance-metric analysis.
            "IS_SAVE_PATCH_DATA": False,  # produce JSON file of every patch object (including, for example,
            # the full history per-patch of different local clustering values).
            "IS_SAVE_PATCH_LOCAL_POP_DATA": False,  # produce a JSON file of every local_population object - however
            # note that this requires IS_SAVE_PATCH_DATA to be true first.
            "IS_ODE_RECORDINGS": False,  # do we save the history of each iteration of the ODE details as an attribute
            # of each local population object (it would then be printed as part of IS_SAVE_PATCH_LOCAL_POP_DATA)?
            # This is memory-intensive and mainly intended for debugging.
            "IS_SAVE_DISTANCE_METRICS": True,  # produce JSON of species and community distribution analysis.
            "IS_PICKLE_SAVE": False,  # save the Python objects.
            "IS_SAVE_CURRENT_MOVE_SCORES": False,  # writes the final movement scores to the simulation-specific folder.
            #
            # Plot control options (requires IS_PLOT to be true):
            "IS_PLOT_LOCAL_TIME_SERIES": False,  # produce plots of all local time-series of species
            # properties, imposed on the same figure.
            "IS_PLOT_LOCAL_PATCH_TIME_SERIES": True,  # produce patch-network plots with local TS on each patch!
            "LOCAL_PLOTS": False,  # produce separate plot files for each patch showing the time-series.
            "IS_PLOT_ACCESSIBLE_SUB_GRAPHS": False,  # patch plots showing the fully-connected network sub-graphs from
            # the POV of each species (can be memory intensive and cause crashes if repeated too often).
            "IS_PLOT_ADJACENCY_SUB_GRAPHS": False,  # plots the undirected adjacency-based sub-graphs, regardless of any
            # species actual ability to traverse them.
            "IS_PLOT_INTERACTIONS": False,  # this draws at least num_species * num_patches plots
            "IS_PLOT_DEGREE_DISTRIBUTION": False,
            "IS_PLOT_UNRESTRICTED_PATHS": False,  # # plots all reachable foraging/direct dispersal paths per species
            # WITHOUT threshold and path-length restriction (crowded plot if species able to traverse most habitats).
            "IS_BIODIVERSITY_ANALYSIS": False,  # produce a species-area curve
            "MIN_BIODIVERSITY_ATTEMPTS": 100,  # used in the estimation of the SAR for very high numbers of patches
        },
    "pop_dyn_para":
        {
            "MU_OVERALL": 1.0,  # scales dispersal for all species and movements
            "GENERAL_DISPERSAL_PENALTY": 0.1,  # in [0, 1], this sets a baseline fractional LOSS for all movement,
            # and is overwritten ONLY if the species-specific cost is HIGHER.
            "COMPETITION_ALPHA_SCALING": 0.25,  # Sets relative strength [0 - 1] of inter-specific competition
            # to intra-specific competition for natural abiotic resources.
            "IS_LOCAL_FORAGING_ENSURED": False,  # if true, all feeding scores within-patch set to 1 (NOT m_i * h_i,k)
            #
            # These act like safety valves - overriding species-specific options if set to False to turn off such acts:
            "IS_NONLOCAL_FORAGING_PERMITTED": True,  # master 'off'-switch - can prevent ALL nonlocal foraging.
            "IS_DISPERSAL_PERMITTED": True,  # master 'off'-switch - can prevent ALL dispersal.
            "IS_PURE_DIRECT_IMPACT": False,  # allows custom ±c*x impact on a species for harvesting or culling etc.
            # Can be specified to occur on a periodic cycle, and the cycle can be offset on certain years or habitats.

            "IS_DIRECT_IMPACT": False,  # allows custom ±c*x*y impacts between species to be specified, inc. mutualism
            "IS_DIRECT_IMPACT_NONLOCAL": False,  # occurs between ALL interacting_populations, not just locally.
            "IS_SPECIES_PERTURBS_ENVIRONMENT": False,  # determines whether species permitted to induce perturbations.
        },
    "perturbation_para":
        {
            # a list of integers from [0 : num_patches - 1] of patches designated reserves and cannot be perturbed:
            "IS_RESERVE_LOAD": False,  # Want to load a previously-drawn reserve set for this spatial network?
            "IS_RESERVE_SAVE": False,  # Want to save this reserve set for the spatial network (overwrites previous)?
            "RESERVE_PATCH_CLUSTERS": [[]],  # default is empty list of lists (per cluster)
            "IS_RESERVE_GENERATION": False,
            "CLUSTERS_MUST_BE_SEPARATED": False,
            "RESERVE_CLUSTERS": None,
            "IS_PLOTS": False,
            "IS_OUTPUT_DATAFILES": False,
            # NO MORE THAN ONE PERTURBATION ARCHETYPE SHOULD BE ENACTED IN A GIVEN TIME-STEP - AS THEY WILL NOT BE
            # SIMULTANEOUS AND AS SYSTEM_STATE.PERTURBATION_HISTORY IS A DICTIONARY AND ONLY HOLDS ONE VALUE PER STEP!
            "PERT_STEP_DICTIONARY": {},  # {101:'a'},  # {100 * x + 50: 'b' for x in range(100)}
            # e.g. {x: 'a' for x in range(2000)} so that pert type 'a' occurs at step x
            "PERT_ARCHETYPE_DICTIONARY": {},  # see comment examples at base of script
        },
    # ------------------------------------- COPY FROM SPECIES REPOSITORY ------------------------------------- #
    # convert these to attributes of the species class, rather than storing them in the parameters
    # species should then not be named directly, but just stored in a dictionary with the names given here
    #
    # editing should be done in the repository - create new copies there if needed with unique names for an experiment,
    # so that everything is saved and not overwritten
    "species_para":
        # {
        #     x: ARTEERI_SAMPLE_MASTER[x] for x in ARTEERI_SAMPLE_MASTER
        # },
        {"test" : ARTEERI_SAMPLE_MASTER["prey"]},
}

# The following are example templates for perturbation parameter sets to replace the PERT_ARCHETYPE_DICTIONARY.
#
# Perturbation type "a" is an example of a perturbation that affects the characteristics of the patch in the spatial
# network, in this case by selecting a random patch, building a box-style cluster of two patches, and perturbing
# both by scaling the current patch quality by 0.5 (this pairs well with natural patch quality restoration).
#
# Perturbation type "b" is an example of a perturbation that directly affects the local populations present in the
# perturbed patches. In this case, with 100% certainty, 20% of the population is immediately killed.
#
# Where multiple instances of the same perturbation are to be called at different time steps (by multiple appearances
# in PERT_STEP_DICTIONARY), you can control the tendency for them to reoccur in, or close to, the same places in the
# network. This is achieved by:
# - "proximity_to_previous": minimum number of steps in the network separating the chosen patches from those previous.
# - "prev_weighting": auto-correlation of perturbation events in space to MOST-RECENT previous ones
#       -- if +1 then 0% (in isolation from all_weighting) to choose a patch of minimal overall distance from most
#           recently-perturbed patches;
#       -- if -1 then 0% to choose a patch of maximal overall distance from most recently-perturbed patches.
# - "all_weighting":  probabilistic weighting to patches according to how many times previously chosen - do they
#           accumulate or spread out?
#       -- if +1 then 0% (in isolation from prev_weighting) to choose least-perturbed patch,
#       -- if -1 then 0% to choose a most-perturbed patch
# The latter two use the following form to modify (by adding to it) the probability distribution of eligible patches:
#       y = |alpha - x|^beta + gamma, where weighting = [relative_weight, alpha, beta, gamma]
#   So relative_weight is the weighting value referenced above, the alpha, beta, gamma control the function shape.
#
# You can also cause the perturbation to spread from the chosen patches (without requiring an additional perturbation)
# using the "contagion_probability", "contagion_delay" and "contagion_cooldown" options.
#
#
#
#
# "PERT_ARCHETYPE_DICTIONARY": {
#     "a": {
#         "perturbation_type": "patch_perturbation",
#         "perturbation_subtype": "change_parameter",
#         # "change_habitat" or "change_parameter" or "remove_patch" or ""change_adjacency"
#         "patch_list_overwrite": None,  # list if desired
#         "patches_affected": [{"num_patches": 2,
#                               "habitat_nums_permitted": None,  # if None then all by default
#                               "initial": ["random"],
#                               "arch_type": "box",
#                               }],
#         "is_pairs": False,
#         "habitat_nums_to_change_to": None,
#         "parameter_change": 0.5,  # numerical value
#         "parameter_change_type": "relative_multiply",  # 'absolute', 'relative_add', or 'relative_multiply'
#         "parameter_change_attr": "quality",  # 'quality' or 'size'
#         "adjacency_change": None,
#         "is_reserves_overwrite": False,
#         "clusters_must_be_separated": True,
#         "proximity_to_previous": 0,  # 0, 1, 2, 3 - will not apply to removal perturbations
#         # [relative_weight, alpha, beta, gamma] or None - preference of total distance from last pert.
#         "prev_weighting": [1, 1, 5, 0],
#         # [relative_weight, alpha, beta, gamma] or None - preference function of previously pert. patches
#         "all_weighting": None,
#         "is_restoration": False,
#         "rebuild_all_patches": False,
#         "contagion_probability": 0.0,  # either float or list of length equal to num habitats
#         "contagion_delay": 0,  # Must be >0 for pert to take effect.
#         "contagion_cooldown": 0,  # Prevents immediate reinfection if >=2*delay.
#     },
# },
#
#
#     "b": {
#         "perturbation_type": "population_perturbation",
#         "perturbation_subtype": "extinction",  # 'dispersal' or 'extinction' or 'displacement'
#         "probability": 1.0,
#         "fraction_of_population": 0.2,
#         "patch_list_overwrite": None,
#         "is_reserves_overwrite": False,
#         "species_affected": None,  # if None (list of names of species) then default is all
#         "all_patches_habitats_affected": None,  # if None (list of numbers of habitat types) then default
#         # is all - but note that this option is only in the case that all patches are being selected from.
#         "patches_affected": None,  # if None (list of patch numbers) default is all except reserves
#         "clusters_must_be_separated": False,
#         "proximity_to_previous": 0,
#         # [relative_weight, alpha, beta, gamma] or None - preference of total distance from last pert.
#         "prev_weighting": None,
#         # [relative_weight, alpha, beta, gamma] or None - preference function of previously pert. patches
#         "all_weighting": [1, 1, 3, 0],
#         "is_restoration": False,
#         "contagion_probability": 0.0,  # either float or list of length equal to num habitats
#         "contagion_delay": 0,  # Must be >0 for pert to take effect.
#         "contagion_cooldown": 0,  # Prevents immediate reinfection if >=2*delay.
#     },
