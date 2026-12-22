function response_statistics(data,out,c,policy)
p=load(fullfile(out,'evaluation','frozen_predictions.mat'));
m=load(fullfile(out,'evaluation','fitted_models.mat'));
folder=fullfile(out,'diagnostics');if ~isfolder(folder),mkdir(folder);end
models={m.lowmodel,m.deltamodel,m.refmodel};names=["low";"difference";"reference"];
v=zeros(3,4);
for j=1:3
 r=models{j};v(j,:)=[r.lengthscale r.ridge r.train_rows r.train_groups];
end
assert(all(v==v(1,:),'all'));
writetable(table(names,v(:,1),v(:,2),v(:,3),v(:,4),'VariableNames',{'model','lengthscale','ridge','rows','groups'}),fullfile(folder,'null_model_parameters.csv'));
X=m.refmodel.Xtrain;Z=(data.X-m.refmodel.xmean)./m.refmodel.xstd;
kernel=@(a,b)exp(-max(0,sum(a.^2,2)+sum(b.^2,2)'-2*(a*b'))/(2*v(1,1)^2*size(X,2)));
N=size(X,1);J=ones(N)/N;
S=ones(size(Z,1),N)/N+kernel(Z,X)*(m.refmodel.L'\(m.refmodel.L\(eye(N)-J)));
ref=data.reference(p.tr,:);low=data.low(p.tr,:);
direct=p.means(p.te,:,3);source=p.means(p.te,:,4);
w0=p.upper(p.te,:,3)-direct;w1=p.upper(p.te,:,4)-source;
maxdiff=@(a,b)max(abs(a-b),[],'all');
n=struct('max_operator_additivity_absolute_error',maxdiff(S*low+S*(ref-low),S*ref),...
 'max_saved_source_minus_direct_absolute_error',maxdiff(p.means(:,:,4),p.means(:,:,3)),...
 'max_reference_operator_implementation_error',maxdiff(S*ref,p.means(:,:,3)),...
 'max_low_operator_implementation_error',maxdiff(S*low,p.means(:,:,1)),...
 'max_interval_upper_difference',maxdiff(p.upper(p.te,:,3),p.upper(p.te,:,4)));
stage.save_json(fullfile(folder,'operator_residuals.json'),struct('null_control',n));
[row,constraint]=ndgrid(find(p.te),1:size(direct,2));
T=table(row(:),constraint(:),direct(:),source(:),source(:)-direct(:),w0(:),w1(:),w1(:)./w0(:),...
 'VariableNames',{'row','constraint','direct_prediction','source_prediction','source_minus_direct','direct_halfwidth','source_halfwidth','width_ratio'});
writetable(T,fullfile(folder,'null_test_prediction_and_interval.csv'));
q=policy.queries;r=policy.table;
if isfield(policy,'timing')
 z=policy.timing;
 assert(height(z)==height(r) && isequal(string(z.method),string(r.method)) && isequal(z.repeat,r.repeat) && ...
   isequal(z.additional_budget_R_equivalent,r.additional_budget_R_equivalent) && isequal(z.selected_geometry,r.selected_geometry));
 r.policy_fit_seconds=z.policy_fit_seconds;r.lookup_wall_seconds=z.lookup_wall_seconds;
end
tr=c.policy.reference_solve_seconds;pre=zeros(height(r),1);known=pre;
for j=1:height(r)
 L=q(string(q.method)==string(r.method(j,:))&q.repeat==r.repeat(j)&q.budget==r.additional_budget_R_equivalent(j),:);
 known(j)=any(L.geometry_id==r.selected_geometry(j)&L.level==2);
 idx=(c.policy.initial_low+c.policy.initial_reference+1):height(L);
 pre(j)=sum(L.level(idx)==2 & L.level(idx-1)==1 & L.geometry_id(idx)==L.geometry_id(idx-1));
end
initial=tr*r.initial_cost_R_equivalent;online=tr*r.online_cost_R_equivalent;last=tr*ones(height(r),1);
fit=r.policy_fit_seconds;solver=initial+online+last;total=solver+fit;
A=table(string(r.method),r.repeat,r.additional_budget_R_equivalent,pre,known,initial,online,last,last.*(1-known),solver,fit,total,total-tr*known,r.lookup_wall_seconds,...
 double(r.reference_feasible),r.mass_kg,r.feasible_mass_regret_fraction,'VariableNames',{'method','repeat','query_budget',...
 'online_reference_actions_with_immediate_low_prequery','final_reference_already_queried','initial_solver_estimate_seconds',...
 'online_solver_estimate_seconds','uniform_final_check_estimate_seconds','cache_aware_final_new_query_estimate_seconds',...
 'total_solver_estimate_seconds','actual_fit_seconds','posthoc_solver_plus_fit_seconds','posthoc_cache_aware_solver_plus_fit_seconds',...
 'actual_lookup_seconds','reference_feasible','mass_kg','conditional_regret'});
writetable(A,fullfile(folder,'query_costs.csv'));
B=table;C=table;
for b=c.policy.budget_reference_equivalents
 for name=string(c.policy.methods)
  i=A.query_budget==b & A.method==name;feasible=i & A.reference_feasible==1;
  B=[B;table(name,b,sum(i),mean(initial(i)),mean(online(i)),mean(last(i)),mean(fit(i)),mean(total(i)),min(total(i)),max(total(i)),...
      sum(feasible),mean(A.conditional_regret(feasible)),sum(A.conditional_regret(i)<1e-8),sum(known(i)))];
 end
 aa=sortrows(A(A.query_budget==b & A.method=="DecisionAdaptive",:),'repeat');
 pp=sortrows(A(A.query_budget==b & A.method=="Periodic",:),'repeat');
 assert(isequal(aa.repeat,pp.repeat));
 C=[C;table(aa.query_budget,aa.repeat,aa.posthoc_solver_plus_fit_seconds-pp.posthoc_solver_plus_fit_seconds,...
    aa.conditional_regret-pp.conditional_regret,aa.actual_fit_seconds-pp.actual_fit_seconds)];
end
B.Properties.VariableNames={'method','query_budget','runs','mean_initial_seconds','mean_online_seconds','mean_uniform_final_check_seconds',...
 'mean_fit_seconds','mean_posthoc_total_seconds','min_posthoc_total_seconds','max_posthoc_total_seconds','feasible_runs','mean_conditional_regret',...
 'candidate_optimum_runs','final_already_queried_runs'};
C.Properties.VariableNames={'query_budget','repeat','adaptive_minus_periodic_posthoc_total_seconds','adaptive_minus_periodic_regret','adaptive_minus_periodic_fit_seconds'};
writetable(B,fullfile(folder,'cost_and_quality_summary.csv'));
writetable(C,fullfile(folder,'paired_adaptive_minus_periodic_cost.csv'));
end
