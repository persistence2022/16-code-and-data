function result=run_supplement(mode)
if nargin==0,mode='checks';end
mode=validatestring(mode,{'checks','formal','mesh','response','finite_update','diameter','auxiliary','generate_auxiliary','figures'});
root=fileparts(mfilename('fullpath'));p=path;d=pwd;cleanup=onCleanup(@()restore_session(p,d));
base=fullfile(root,'research_base');research=fullfile(base,'research');
addpath(research,fullfile(research,'code'),fullfile(research,'pisa_model'),fullfile(base,'mesh_verification','code'),'-begin');
evalbase=fullfile(base,'auxiliary_evaluation');src=fullfile(evalbase,'inputs','formal');
out=fullfile(root,'outputs',mode);if ~isfolder(out),mkdir(out);end
result=struct;
switch mode
 case 'checks'
  result=run_research('checks');
 case 'formal'
  result=run_research('analysis');
 case 'mesh'
  result=mesh_comparison(out,research);
 case 'response'
  [z,s,t]=factor_response(out,'branch');
  m=factor_response(out,'crossed');
  result=struct('comparisons',height(z),'matched_controls',height(m),'max_matched_control_error',max(m.relative_control_error),...
   'max_continuation_change',max(m.continuation_change),'sampled_tangents',height(s),'max_control_error',max(z.relative_control_error),...
   'max_product_error',max(z.relative_product_error),'max_chord_error',max(t.relative_error(t.intervals==64)));
 case 'finite_update'
  z=integrate_soil_update(out,false);
  s=compare_nominal_channels(out);assert(height(s)==height(z));
  r=check_finite_update(out,z);
  result=struct('comparisons',height(z),'max_relative_closure',max(z.relative_closure),...
   'max_mesh_change_pp',max(abs(r.missed_change_pp)),'max_integration_change_pp',max(r.max_share_change_pp));
 case 'diameter'
  addpath(fullfile(root,'diameter_study'),'-begin');
  T=diameter_sensitivity(root,fullfile(out,'sensitivity.csv'));
  result=struct('comparisons',height(T),'maximum_residual',max(T.max_residual));
 case {'auxiliary','generate_auxiliary'}
  aux=fullfile(root,'auxiliary_generation');
  addpath(aux,fullfile(aux,'physics'),fullfile(evalbase,'code','prediction'),'-begin');
  if strcmp(mode,'auxiliary')
   F=load(fullfile(src,'data_formal.mat'));P=load(fullfile(src,'data_policy.mat'));
   data=F.data;pool=P.data;
   c=jsondecode(fileread(fullfile(src,'configuration.json')));
   c.policy.methods=reshape(c.policy.methods,1,[]);
   c.policy.budget_reference_equivalents=reshape(c.policy.budget_reference_equivalents,1,[]);
   x=jsondecode(fileread(fullfile(src,'development_query_cost.json')));costs=x.cost_seconds(:)';
  else
   c=analysis_config();
   [data,info]=stage.generate_data(c,'formal',out);assert(info.invalid_model_rows==0);
   [pool,poolinfo]=stage.generate_data(c,'policy',out);assert(poolinfo.invalid_model_rows==0);
   dev=string(data.split)=="dev";costs=[median(data.elapsed(dev,1)),median(data.elapsed(dev,4))];
  end
  assert(isempty(intersect(data.X,pool.X,'rows')));
  assert(max(abs(data.utilization_all-data.responses./reshape(data.limits,[],1,3)),[],'all')<1e-14);
  c.policy.relative_cost=costs/costs(2);c.policy.reference_solve_seconds=costs(2);
  opts=struct('approval_fractions',unique([.1:.1:1,.25,.75]),'bootstrap_seed',c.seeds.bootstrap);
  e=run_evaluation(data,fullfile(out,'evaluation'),opts);
  b=run_budget_study(pool,c,fullfile(out,'policy'));
  if strcmp(mode,'auxiliary')
   b.timing=readtable(fullfile(evalbase,'plotting','reference_results','policy','policy_results.csv'),'TextType','string');
  end
  response_statistics(data,out,c,b);
  result=struct('designs',size(data.X,1),'candidates',size(pool.X,1),'effects',height(e.paired_effects),...
   'selections',height(b.table),'relative_cost',c.policy.relative_cost(1));
 case 'figures'
  result=run_research('figures');
  plots=fullfile(evalbase,'plotting');
  addpath(fullfile(plots,'auxiliary_plots'),fullfile(plots,'evaluation_plots'),fullfile(root,'auxiliary_generation'),'-begin');
  plot_auxiliary_results(fullfile(plots,'reference_results'));
  plot_evaluation_results(fullfile(plots,'reference_diagnostics'));
  plot_freezing_mesh;
  plot_finite_update(fullfile(research,'reference_results','finite_update'),out);
  plot_matched_channels(fullfile(research,'reference_results','finite_update'),out);
  plot_response_factors(fullfile(research,'reference_results','response'),out);
  plot_common_load(fullfile(root,'diameter_study','sensitivity.csv'),out);
  plot_transition_limits(root,out);
  plot_wall_limits(root,out);
end
end
function restore_session(p,d)
path(p);cd(d);
end
