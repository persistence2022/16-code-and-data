function [out,stem]=figure_output(id)
root=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
out=fullfile(root,'outputs','figures');if ~isfolder(out),mkdir(out);end
if nargin==0,return;end
switch char(id)
 case 'Fig04_evidence_coverage',stem='Figure_03';
 case 'Fig06_clay_design_curves',stem='Figure_05';
 case 'Fig07_sand_design_curves',stem='Figure_06';
 case 'Fig10_prediction_errors',stem='Figure_07';
 case 'Fig18_adjoint_consistency',stem='Figure_08';
 case 'Fig14_geometry_counterfactuals',stem='Figure_12';
 case 'Fig15_frozen_diameter_bias',stem='Figure_13';
 case 'Fig36_mesh_effect_on_freezing',stem='Figure_14';
 case 'Fig16_adjoint_decomposition',stem='Figure_15';
 case 'Fig27_soil_derivative_channels',stem='Figure_16';
 case 'Fig11_reaction_channels',stem='Figure_17';
 case 'Fig17_depth_resolved_sensitivity',stem='Figure_18';
 case 'Fig21_dunkirk_field_curves',stem='Figure_09';
 case 'Fig22_cowden_field_curves',stem='Figure_10';
 case 'Fig23_field_metric_errors',stem='Figure_11';
 case 'F037_finite_diameter_effects',stem='Figure_19';
 case 'F039_force_displacement_factors',stem='Figure_20';
 case 'Figure_21',stem='Figure_21';
 case 'Figure_22',stem='Figure_22';
 case 'Fig05_soil_inputs',stem='Figure_S01';
 case 'Fig20_published_table_reproduction',stem='Figure_S02';
 case 'Fig28_independent_numerical_checks',stem='Figure_S03';
 case 'Fig08_clay_moment_profiles',stem='Figure_S04';
 case 'Fig09_sand_moment_profiles',stem='Figure_S05';
 case 'Fig13_beam_assumptions',stem='Figure_S06';
 case 'Fig29_large_pile_baseline_curves',stem='Figure_S07';
 case 'Fig30_baseline_regime_tradeoffs',stem='Figure_S08';
 case 'Fig19_soil_sensitivity',stem='Figure_S09';
 case 'Fig12_component_ablation',stem='Figure_S10';
 case 'Fig26_field_load_transfer',stem='Figure_S11';
 case 'Fig24_baseline_parameter_dependence',stem='Figure_S12';
 case 'Fig25_field_scenario_tradeoffs',stem='Figure_S13';
 case 'Fig02_design_and_cost',stem='Figure_S14';
 case 'Fig09_matched_decision_quality',stem='Figure_S15';
 case 'E01_additive_smoother_null',stem='Figure_S16';
 case 'Fig10_budgeted_design_outcomes',stem='Figure_S17';
 case 'E02_query_and_total_cost',stem='Figure_S18';
 case 'F038_matched_channels',stem='Figure_S19';
 otherwise,error('Figure:UnknownIdentifier','Unknown figure %s',id);
end
end
