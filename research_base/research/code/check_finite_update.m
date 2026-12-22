function z=check_finite_update(out,primary)
fine=integrate_soil_update(fullfile(out,'dense'),false,64);
assert(isequal(primary.case_id,fine.case_id) && isequal(primary.load_fraction,fine.load_fraction));
valid=@(t,n)all(t.subintervals>=n & t.relative_closure<=1e-3 & t.relative_refinement<=1e-3 & t.relative_step_change<=5e-4);
assert(valid(primary,16) && valid(fine,64));
z=table;
for i=1:height(primary)
 a=primary(i,:);b=fine(i,:);c=a.case_id;
 [cfg,g]=design_config(c);cfg.allow_extrapolation=true;cfg.n_elements=80;
 t=g(2);L=g(3);h=g(4);D0=g(1);D=a.D_m;
 hs=linspace(0,a.H_N,40)';loading=struct('H_N',hs,'M_Nm',-h*hs);
 geom=[D0 D0;D D0;D D;D0 D];v=zeros(1,4);res=v;passed=false;
 for tol=[1e-9 3e-9]
  cfg.relative_tolerance=tol;
  try
   for j=1:4
    cfg.soil_diameter_m=geom(j,2);
    r=solve_pisa(cfg,geom(j,1),t,L,loading);
    v(j)=r.all_dofs(1,end);res(j)=max(r.response.relative_residual);
   end
   passed=true;break
  catch why
   if isempty(regexp(why.message,'Newton line search failed|converg|iterations','once')) || tol==3e-9,rethrow(why);end
  end
 end
 assert(passed && max(res)<tol && v(1)>v(3));
 mu=100*(v(2)-v(3))/(v(1)-v(3));mu0=100*(v(1)-v(4))/(v(1)-v(3));
 v0=[a.v_nominal_m a.v_frozen_m a.v_updated_m a.v_soil_first_m];
 k={'p_m','m_m','HB_m','MB_m'};
 frac1=a{:,k}/a.integrated_gap_m;frac2=b{:,k}/b.integrated_gap_m;
 z=[z;table(c,a.load_fraction,b.subintervals,b.relative_closure,100*max(abs(frac1-frac2)),tol,max(res),v(1),v(2),v(3),v(4),max(abs(v./v0-1)),mu,mu-a.missed_pct,mu0,mu0-a.soil_first_pct,...
 'VariableNames',{'case_id','load_fraction','fine_subintervals','fine_closure','max_share_change_pp','tolerance_80','max_residual_80','v0_80_m','vF_80_m','vU_80_m','vS_80_m','max_relative_mesh_shift','missed_80_pct','missed_change_pp','soil_first_80_pct','soil_first_change_pp'})];
 writetable(z,fullfile(out,'refinement_checks.csv'));
end
end
