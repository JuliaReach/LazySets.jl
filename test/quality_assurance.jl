using SafeTestsets

@safetestset "ExplicitImports tests" begin
    import LazySets, ExplicitImports

    ignores_all_explicit_imports_are_public = (:GLOBAL_RNG, :SamplerType, :product, :checksquare,
                                               :Arrays,
                                               Symbol("@assert"), :are_assertions_enabled,
                                               # package extensions
                                               # LazySetsExt
                                               :AbstractLinearMapAlgorithm, :HPoly, :LinearMapVRep,
                                               :STAR, :default_polyhedra_backend,
                                               :_Ballp_special_cases, :_HPolyhedron,
                                               :_absorb_generators_spz, :_an_element_halfspace,
                                               :_an_element_helper_hyperplane, :_center,
                                               :_constraints_list_Vector,
                                               :_constraints_list_hparallelotope,
                                               :_constraints_list_hyperplane,
                                               :_constraints_list_singleton_Vector,
                                               :_convert_HPolygon, :_difference_universe2,
                                               :_infeasible_constraints_list,
                                               :_intersection_vrep_2d,
                                               :_isdisjoint_hyperplane_hyperplane,
                                               :_linear_map_hrep, :_linear_map_hrep_helper,
                                               :_linear_map_vrep, :_linear_map_zonotope, :_max,
                                               :_min, :_minkowski_difference_emptyset,
                                               :_minkowski_difference_emptyset2,
                                               :_minkowski_difference_universe2,
                                               :_non_element_halfspace, :_normalize_halfspace,
                                               :_sort_constraints, :_ρ_vertices,
                                               :_σ_hyperplane_halfspace, :_σ_vertices, :_tohrep,
                                               :_witness_result_empty, Symbol("@validate"),
                                               Symbol("@validate_commutative"),
                                               # LazySetsCDDLibExt
                                               :Library, :default_cddlib_backend,
                                               # LazySetsDistributionsExt
                                               :RejectionSampler, :_sample_unit_nball_muller!,
                                               :_sample_unit_nsphere_muller!,
                                               # LazySetsExpokitExt
                                               :_expmv, :exponential_backend,
                                               :set_exponential_backend!,
                                               # LazySetsIntervalBoxesExt
                                               :_difference,
                                               # LazySetsIntervalConstraintProgrammingExt
                                               :invokelatest, :parse,
                                               :_contract_zonotope_halfspace_ICP,
                                               # LazySetsIntervalMatricesExt
                                               :_exp_remainder, :taylor_expmap_remainder,
                                               # LazySetsGeometryBasicsExt
                                               :_area_polytope_3D, :_area_triangle_3D!,
                                               # LazySetsIpoptExt
                                               :_default_nln_solver,
                                               # LazySetsMakieExt
                                               :Automatic,
                                               # LazySetsMiniQhullExt
                                               :_triangulate_delaunay,
                                               # LazySetsOptimExt
                                               :_line_search_optim,
                                               # LazySetsPolyhedraExt
                                               :EXACT, :EliminationAlgorithm, :GLPK_ON,
                                               :LinearMapElimination, :Mesh,
                                               :default_lp_solver_polyhedra,
                                               :default_polyhedra_backend_1d,
                                               :default_polyhedra_backend_nd, :hcartesianproduct,
                                               :hvectortype, :setvrep!, :supportssolver,
                                               :vcartesianproduct, :_area_Polyhedra,
                                               :_backend_solver_nd,
                                               :_cartesian_product_hrep_polyhedra,
                                               :_cartesian_product_vrep, :_convex_hull,
                                               :_get_elimination_instance,
                                               :_isempty_polyhedron_polyhedra,
                                               :_is_polyhedra_backend,
                                               :_minkowski_sum_hrep_preprocess,
                                               :_removehredundancy!, :_removevredundancy!,
                                               :_remove_redundant_vertices, :_vertices_list,
                                               # LazySetsRangeEnclosuresExt
                                               :AbstractEnclosureAlgorithm, :_ρ_range_enclosures,
                                               # LazySetsRecipesBaseExt
                                               :apply_recipe, :plot_recipe, :plot_vlist,
                                               :_plot_recipe_3d_polytope,
                                               # LazySetsSCSExt
                                               :Optimizer, :OptimizerWithAttributes, :Silent,
                                               :sdp_solver, :set_sdp_solver!, :_default_sdp_solver,
                                               # LazySetsSetProgExt
                                               :InteriorPoint, :Translation, :ellipsoid,
                                               :_underapproximate_ellipsoid, :default_sdp_solver,
                                               # LazySetsStaticArraysCoreExt
                                               :AbstractReductionMethod, :GIR05, :_convert_static,
                                               :_genmat_static, :_hcat_KLred, :_interval_hull,
                                               :_split_ret, :_to_colVector, :dir_east, :dir_north,
                                               :dir_south, :dir_west,
                                               # LazySetsSymbolicsExt (not needed in v"1.12")
                                               :Arr, :BasicSymbolic, :Symbolic, :get_variables,
                                               :gradient, :value,
                                               # LazySetsTaylorModelsExt
                                               :default_space, :in_base, :numtype, :sym_box,
                                               :sym_itv, :zero_box, :zero_itv)
    ignores_all_explicit_imports_via_owners = (:BasicSymbolic,
                                               # imported from LazySets in package extensions on purpose
                                               Symbol("@assert"))
    ignores_all_qualified_accesses_are_public = (:EXACT, :SIMPLEX, :Assertions, :Commutative,
                                                 :Comparison, :Ellipsoid, :Optimizer, :commutative,
                                                 :get_degrees, :uniontypes,
                                                 # fixed in versions after v"1.10"
                                                 :get_extension, :parse)
    ignores_no_stale_explicit_imports = (
                                         # used in macro expansions
                                         Symbol("@assert"), :are_assertions_enabled,
                                         # required for documentation
                                         :apply_recipe,
                                         # LazySetsIntervalConstraintProgrammingExt
                                         Symbol("@variables"))
    ExplicitImports.test_explicit_imports(LazySets;
                                          all_explicit_imports_are_public=(ignore=ignores_all_explicit_imports_are_public,),
                                          all_explicit_imports_via_owners=(ignore=ignores_all_explicit_imports_via_owners,),
                                          all_qualified_accesses_are_public=(ignore=ignores_all_qualified_accesses_are_public,),
                                          no_stale_explicit_imports=(ignore=ignores_no_stale_explicit_imports,))
end

@safetestset "JET tests" begin
    import LazySets, JET

    # false positives for Base functionality
    JET.test_package(LazySets; target_modules=(LazySets,))
end

@safetestset "Aqua tests" begin
    import LazySets, Aqua

    Aqua.test_all(LazySets)
end
