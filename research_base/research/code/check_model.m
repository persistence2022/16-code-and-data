function result=check_model
root=fileparts(fileparts(mfilename('fullpath')));
pointers={'current_design_formal.json','current_mechanism.json',...
 fullfile('field_validation','current_formal.json'),fullfile('design_baselines','current_formal.json')};
required={{'curve_metrics.csv','predicted_curves.csv','matched_load_moments.csv'},...
 {'geometry_counterfactuals.csv','adjoint_derivatives.csv','soil_sensitivity_curves.csv'},...
 {'field_metrics.csv','numerical_checks/mesh_convergence.csv'},...
 {'curve_metrics.csv','numerical_checks/mesh_refinement.csv'}};
resolved=cell(4,1);method=cell(4,1);
for k=1:4
 [resolved{k},~,method{k}]=resolve_current_run(fullfile(root,pointers{k}),root);
 for j=1:numel(required{k}),assert(isfile(fullfile(resolved{k},required{k}{j})),'Missing required result: %s',required{k}{j});end
end
T=readtable(fullfile(resolved{2},'geometry_counterfactuals.csv'));
assert(all(ismember({'soil_parameter_domain','actual_geometry_domain','w_within_0p1D'},T.Properties.VariableNames)));
valid=false(height(T),1);
for k=1:height(T)
 [~,g]=design_config(T.case_id(k));D=T.D_m(k);
 valid(k)=D>=5&&D<=10&&g(3)/D>=2&&g(3)/D<=6&&g(4)/D>=5&&g(4)/D<=15;
end
assert(all(valid==T.actual_geometry_domain),'Stored actual-domain labels disagree with geometry.');

cfg=pisa_config('dunkirk');cfg.n_elements=20;
r=solve_pisa(cfg,10,.091,20,struct('control','head_displacement','w_m',[0;.001],'eccentricity_m',50));
assert(all(isfinite(r.response.H_N))&&max(r.response.relative_residual)<=cfg.relative_tolerance);
result=struct('geometry_rows',height(T),'actual_geometry_exceedances',sum(~valid),...
 'soil_parameter_exceedances',sum(~T.soil_parameter_domain),'displacement_exceedances',sum(~T.w_within_0p1D),...
 'solve_states',height(r.response),'max_relative_residual',max(r.response.relative_residual));
end
