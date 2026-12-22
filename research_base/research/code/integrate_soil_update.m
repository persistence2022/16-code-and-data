function summary=integrate_soil_update(out,smoke,minimum)
if nargin<3,minimum=16;end
if nargin<2,smoke=false;end
if ~isfolder(out),mkdir(out);end
root=fileparts(fileparts(mfilename('fullpath')));
G=readtable(fullfile(root,'reference_results','mechanisms','geometry_counterfactuals.csv'),'TextType','string');
A=readtable(fullfile(root,'reference_results','mechanisms','adjoint_derivatives.csv'),'TextType','string');
T=readtable(fullfile(root,'sources','design_benchmarks','published_design_curves.csv'),'TextType','string');
cases=["Clay_D1","Clay_D2","Sand_D2t_Dr55","Sand_D2t_Dr85"];
loads=[.1 .5 1];
if smoke,cases=cases([2 3]);loads=1;end
summary=table;steps=table;states=table;
x=(0:8)'/8;
assert(abs(simpson_values(x.^3,8)-.25)<5e-15)
for c=cases
 [cfg,g]=design_config(c);cfg.allow_extrapolation=true;
 D0=g(1);D=1.1*D0;t=g(2);L=g(3);h=g(4);delta=D-D0;
 [ab,ord]=published_curve(T,c,'3D','ult');Href=interp1(ab,ord,D0/10);
 for f=loads
  H=Href*f;hs=linspace(0,H,40)';loading=struct('H_N',hs,'M_Nm',-h*hs);
  gn=G(G.case_id==c & G.load_fraction==f,:);
  an=A(A.case_id==c & A.load_fraction==f & A.relative_step==1e-4,:);
  assert(height(gn)==10 && height(an)==1)
  b=cfg;b.soil_diameter_m=D0;
  nominal=solve_pisa(b,D0,t,L,loading);v0=nominal.all_dofs(1,end);
  b.soil_diameter_m=D;
  reverse=solve_pisa(b,D0,t,L,loading);vs=reverse.all_dofs(1,end);
  history=nan(257,17);prev=nan(1,4);pass=false;
  for n=[4 8 16 32 64 128 256]
   ids=1+(0:n)*256/n;
   for j=ids
    if ~isnan(history(j,1)),continue;end
    tau=(j-1)/256;ds=D0+tau*delta;
    history(j,:)=state(cfg,D,t,L,h,ds,D0,loading,H);
   end
   rows=history(ids,:);
   vf=rows(1,2);vu=rows(end,2);gap=vf-vu;gain=v0-vu;
   assert(gap>0 && gain>0)
   area=-delta*simpson_values(rows(:,3:6),n);
   half=-delta*simpson_values(rows(:,7:10),n);
   closure=abs(sum(area)-gap)/gap;
   refinement=sum(abs(area-prev))/gap;step_change=sum(abs(area-half))/gap;
   pass=n>=minimum && closure<=1e-3 && refinement<=1e-3 && step_change<=5e-4;
   steps=[steps;table(c,f,n,area(1),area(2),area(3),area(4),gap,closure,refinement,step_change,...
    'VariableNames',{'case_id','load_fraction','subintervals','p_m','m_m','HB_m','MB_m','gap_m','relative_closure','relative_refinement','relative_step_change'})];
   prev=area;
   if pass,break;end
  end
  old=[gn.w_m(gn.D_ratio==1 & gn.treatment=="Updated"),gn.w_m(gn.D_ratio==1.1 & gn.treatment=="Frozen"),gn.w_m(gn.D_ratio==1.1 & gn.treatment=="Updated")];
  endpoints=max(abs([v0 vf vu]-old)./old);assert(endpoints<=1e-7)
  assert(max(rows(:,12))<1e-9 && max(rows(:,13))<1e-6 && max(rows(:,14))<1e-6)
  nominal_ok=nominal.domain.all_in_domain && v0/D0<=.1;
  forward_ok=all(rows(:,11)==1);reverse_ok=reverse.domain.all_in_domain && vs/D0<=.1;
  missing=100*gap/gain;first=100*(v0-vs)/gain;
  local=-delta*an.soil_derivative;
  actual=100*gain/v0;frozen=100*(v0-vf)/v0;
  assert(abs(missing-100*(actual-frozen)/actual)<1e-8);
  summary=[summary;table(c,f,H,D0,D,v0,vf,vu,vs,100*gap/vu,actual,frozen,missing,first,missing-first,gap,local,100*(local/gap-1),sum(area),area(1),area(2),area(3),area(4),n,closure,refinement,step_change,nominal_ok,forward_ok,reverse_ok,endpoints,...
   'VariableNames',{'case_id','load_fraction','H_N','D0_m','D_m','v_nominal_m','v_frozen_m','v_updated_m','v_soil_first_m','bias_pct','reduction_updated_pct','reduction_frozen_pct','missed_pct','soil_first_pct','order_difference_pp','gap_m','nominal_linear_gap_m','linear_gap_error_pct','integrated_gap_m','p_m','m_m','HB_m','MB_m','subintervals','relative_closure','relative_refinement','relative_step_change','nominal_in_domain','path_in_domain','soil_first_in_domain','endpoint_relative_difference'})];
  tab=array2table(rows,'VariableNames',{'Ds_m','v_m','gp','gm','gHB','gMB','half_gp','half_gm','half_gHB','half_gMB','in_domain','residual','adjoint_forward_relative','channel_relative','force_balance_relative','moment_balance_relative','v_over_D'});
  tab=addvars(tab,repmat(c,n+1,1),repmat(f,n+1,1),(0:n)'/n,'Before',1,'NewVariableNames',{'case_id','load_fraction','tau'});
  states=[states;tab];
  fprintf('%s %.2g  n=%d  closure=%.4g  order=%.4g\n',c,f,n,closure,missing-first);
  writetable(summary,fullfile(out,'finite_update.csv'));writetable(steps,fullfile(out,'integration_levels.csv'));writetable(states,fullfile(out,'diameter_path.csv'));
 end
end
assert(all(summary.subintervals>=minimum & summary.relative_closure<=1e-3 & summary.relative_refinement<=1e-3 & summary.relative_step_change<=5e-4) && height(summary)==numel(loads)*numel(cases))
end
function z=state(cfg,D,t,L,h,ds,D0,loading,H)
cfg.soil_diameter_m=ds;
rr=solve_pisa(cfg,D,t,L,loading);
a=pisa_assemble(cfg,D,t,L);q=rr.all_dofs(:,end);J=rr.final_tangent;
ev=zeros(a.ndof,1);ev(1)=1;F=zeros(a.ndof,1);F(1:2)=[H;-h*H];
lam=J'\ev;adj=0;partition=0;
terms=zeros(1,8);
for j=1:2
 step=D0*1e-4/2^(j-1);p=cfg;p.soil_diameter_m=ds+step;m=cfg;m.soil_diameter_m=ds-step;
 [rp,~,op]=pisa_residual(p,pisa_assemble(p,D,t,L),D,q,F);
 [rm,~,om]=pisa_residual(m,pisa_assemble(m,D,t,L),D,q,F);
 r=(rp-rm)/(2*step);
 gp=-(a.N*lam)'*(a.weights.*(op.p_N_per_m-om.p_N_per_m))/(2*step);
 gm=-(a.T*lam)'*(a.weights.*(op.m_N-om.m_N))/(2*step);
 gh=-lam(a.base_dofs(1))*(op.Hb_N-om.Hb_N)/(2*step);
 gb=-lam(a.base_dofs(2))*(op.Mb_Nm-om.Mb_Nm)/(2*step);
 terms((j-1)*4+(1:4))=[gp gm gh gb];
 ga=-lam'*r;direct=-(J\r);
 adj=max(adj,abs(ga-direct(1))/max(1e-12,abs(ga)));
 partition=max(partition,abs(ga-(gp+gm+gh+gb))/max(1e-12,abs(ga)));
end
ok=rr.domain.all_in_domain && D>=5 && D<=10 && L/D>=2 && L/D<=6 && h/D>=5 && h/D<=15 && q(1)/D<=.1;
z=[ds q(1) terms ok max(rr.response.relative_residual) adj partition abs(rr.force_balance_error_N/H) abs(rr.moment_balance_error_Nm/(H*h)) q(1)/D];
end
function v=simpson_values(y,n)
v=(y(1,:)+y(end,:)+4*sum(y(2:2:end-1,:),1)+2*sum(y(3:2:end-2,:),1))/(3*n);
end
