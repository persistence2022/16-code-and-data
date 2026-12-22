function result=mesh_comparison(out,base)
strict=solve_mesh(strings(0),1e-9,base,fullfile(out,'strict'));
diagnostic=solve_mesh("Clay_D1",3e-9,base,fullfile(out,'diagnostic'));
result=struct;
for name=["response","freezing_bias"]
 T=[strict.(name);diagnostic.(name)];
 if name=="response",filename='targeted_mesh_responses_combined.csv';else,filename='targeted_freezing_bias_combined.csv';end
 writetable(T,fullfile(out,filename));result.(name)=height(T);
end
end
function result=solve_mesh(caseSubset,tolerance,base,out)
if ~isfolder(out),mkdir(out);end
[run,~]=resolve_current_run(fullfile(base,'current_mechanism.json'),base);
old=readtable(fullfile(run,'geometry_counterfactuals.csv'),'TextType','string');
curves=readtable(fullfile(base,'sources','design_benchmarks','published_design_curves.csv'));
cases=["Clay_D1","Clay_D2","Sand_D2t_Dr55","Sand_D2t_Dr85"];
if ~isempty(caseSubset),cases=cases(ismember(cases,string(caseSubset)));end
rows=table;failures=table;
for id=cases
 [cfg,g]=design_config(id);D0=g(1);D=1.1*D0;t=g(2);L=g(3);h=g(4);
 [x,y]=published_curve(curves,id,'3D','ult');H=interp1(x,y,D0/10);
 load=struct('H_N',linspace(0,H,40)','M_Nm',-h*linspace(0,H,40)');
 for treatment=["Updated","Frozen"]
  c=cfg;c.n_elements=80;c.allow_extrapolation=true;c.relative_tolerance=tolerance;
  if treatment=="Frozen",c.soil_diameter_m=D0;end
  reference=old(old.case_id==id&old.treatment==treatment&old.load_fraction==1&abs(old.D_ratio-1.1)<1e-12,:);
  assert(height(reference)==1);
  try
   r=solve_pisa(c,D,t,L,load);v=r.response.head_w_m(end);
   row=table(id,treatment,80,H,D,reference.w_m,v,v/reference.w_m-1,...
       r.response.head_theta_rad(end),max(r.response.relative_residual),...
       r.force_balance_error_N,r.moment_balance_error_Nm,...
       reference.actual_geometry_domain,...
       'VariableNames',{'case_id','treatment','elements','H_N','D_m','v40_m','v80_m',...
       'relative_displacement_change','theta80_rad','max_relative_residual',...
       'force_balance_N','moment_balance_Nm','actual_geometry_domain'});
   rows=[rows;row];
   save(fullfile(out,char(id+"_"+treatment+"_ne80.mat")),'r','g','load');
   fprintf('%s %s v40=%.12g v80=%.12g relative=%.8g\n',id,treatment,reference.w_m,v,v/reference.w_m-1);
  catch err
   failures=[failures;table(id,treatment,string(err.identifier),string(err.message),...
       'VariableNames',{'case_id','treatment','identifier','message'})];
   fprintf('FAILED %s %s: %s\n',id,treatment,err.message);
  end
  writetable(rows,fullfile(out,'response_mesh_comparison.csv'));
 end
end
bias=table;
for id=cases
 u=rows(rows.case_id==id&rows.treatment=="Updated",:);f=rows(rows.case_id==id&rows.treatment=="Frozen",:);
 if height(u)~=1||height(f)~=1,continue,end
 b40=100*(f.v40_m/u.v40_m-1);b80=100*(f.v80_m/u.v80_m-1);change=b80-b40;

 bias=[bias;table(id,b40,b80,change,u.actual_geometry_domain,...
   'VariableNames',{'case_id','bias40_percent','bias80_percent','bias_change_percentage_points','actual_geometry_domain'})];
end
writetable(bias,fullfile(out,'freezing_bias_mesh_comparison.csv'));
if ~isempty(failures),writetable(failures,fullfile(out,'failed_cases.csv'));end
rows.diagnostic_tolerance=repmat(tolerance,height(rows),1);
bias.diagnostic_tolerance=repmat(tolerance,height(bias),1);
result=struct('response',rows,'freezing_bias',bias);
end
