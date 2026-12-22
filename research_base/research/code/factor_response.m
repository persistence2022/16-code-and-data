function [summary,nodes,levels]=factor_response(out,mode)
if nargin<2,mode='branch';end
if ~isfolder(out),mkdir(out);end
mode=validatestring(mode,{'module','smoke','branch','crossed'});
summary=table;nodes=table;levels=table;
for power=[1 2 3]
 v=linspace(.2,.8,17)';x=7*v.^power;y=11*v.^power;
 u=x(end);
 assert(abs(integrate_mean(7*power*v.^(power-1))-(x(end)-x(1))/.6)<2e-13)
 vf=(u/7)^(1/power);vu=(u/11)^(1/power);
 a=paired_factors([7*vu^power 7*vf^power;11*vu^power 11*vf^power],vu,vf);
 assert(max(abs(a(:,1).*a(:,2)-(vf/vu-1)))<2e-14)
 if power==1,assert(max(abs(a(:,2)-1))<1e-13);else,assert(all(a(:,2)<1));end
 assert(all(y>x))
end
if strcmp(mode,'module'),return,end
if strcmp(mode,'crossed'),summary=crossed(out,mode);return,end
root=fileparts(fileparts(which('design_config')));
bench=readtable(fullfile(root,'sources','design_benchmarks','published_design_curves.csv'),'TextType','string');
old=readtable(fullfile(root,'reference_results','mechanisms','geometry_counterfactuals.csv'),'TextType','string');
cases=["Clay_D1","Clay_D2","Sand_D2t_Dr55","Sand_D2t_Dr85"];
loads=[.1 .5 1];diam=[1.05 1.10];meshes=[40 80];
if strcmp(mode,'smoke'),cases=cases([2 3]);loads=1;diam=1.1;meshes=40;end
for id=cases
 [base,g]=design_config(id);base.allow_extrapolation=true;
 d0=g(1);h=g(4);
 [xx,yy]=published_curve(bench,id,'3D','ult');href=interp1(xx,yy,d0/10);
 for d=diam
  D=d*d0;
  for f=loads
   H=f*href;
   rows=old(old.case_id==id & old.D_ratio==d & old.load_fraction==f,:);
   assert(height(rows)==2 && max(abs(rows.H_N/H-1))<1e-10)
   vref=[rows.w_m(rows.treatment=="Updated"),rows.w_m(rows.treatment=="Frozen")];
   for ne=meshes
    cfg=base;cfg.n_elements=ne;cfg.relative_tolerance=1e-9;
    
    try
     [r,pts,q]=compare(cfg,g,D,H,ne==40);
    catch ex
     if ~(ne==80 && id=="Clay_D1" && ~isempty(regexp(ex.message,'Newton|converge','once'))),rethrow(ex),end
     cfg.relative_tolerance=3e-9;
     [r,pts,q]=compare(cfg,g,D,H,ne==40);
    end
    shift=max(abs([r.vU_m r.vF_m]./vref-1));
    if ne==40,assert(shift<=1e-7);end
    r=addvars(r,id,d,f,ne,cfg.relative_tolerance,shift,'Before',1,'NewVariableNames',{'case_id','D_ratio','load_fraction','elements','residual_tolerance','relative_endpoint_shift'});
    summary=[summary;r];
    if ne==40
     nodes=[nodes;prefix(pts,id,d,f)];
     levels=[levels;prefix(q,id,d,f)];
    end
    fprintf('%s, D/D0=%.2f, f=%.1f, n=%i, bias %.6f, ratios %.6f %.6f, gains %.6f %.6f\n',id,d,f,ne,r.bias_pct,r.rF_pct,r.rU_pct,r.aF,r.aU);
   end
   writetable(summary,fullfile(out,'response_factors.csv'));
   writetable(nodes,fullfile(out,'tangent_samples.csv'));
   writetable(levels,fullfile(out,'tangent_integrals.csv'));
  end
 end
end
assert(height(summary)==numel(cases)*numel(loads)*numel(diam)*numel(meshes))
end
function T=prefix(T,id,d,f)
k=ones(height(T),1);
T=addvars(T,repmat(id,height(T),1),d*k,f*k,'Before',1,'NewVariableNames',{'case_id','D_ratio','load_fraction'});
end
function [row,allpts,levels,extra]=compare(cfg,g,D,H,do_quad,nsub)
if nargin<6,nsub=16;end
extra=[0 0];
t=g(2);L=g(3);h=g(4);d0=g(1);
v=zeros(1,2);domain=true;res=0;balance=0;allpts=table;levels=table;
hs=linspace(0,H,40)';
for j=1:2
 if j==1,cfg.soil_diameter_m=D;else,cfg.soil_diameter_m=d0;end
 rr=solve_pisa(cfg,D,t,L,struct('H_N',hs,'M_Nm',-h*hs));
 v(j)=rr.all_dofs(1,end);
 assert(all(diff(rr.response.head_w_m)>0));
 domain=domain && rr.domain.all_in_domain && v(j)/D<=.1;
 res=max(res,max(rr.response.relative_residual));
 balance=max([balance abs(rr.force_balance_error_N/H) abs(rr.moment_balance_error_Nm/(H*h))]);
end
domain=domain && D>=5 && D<=10 && L/D>=2 && L/D<=6 && h/D>=5 && h/D<=15;
u=v(1);w=v(2);assert(w>u && u>0);
forces=zeros(2);ctrl=0;
for j=1:2
 if j==1,cfg.soil_diameter_m=d0;name="Frozen";else,cfg.soil_diameter_m=D;name="Updated";end
 if do_quad,list=[64 128 256 512 1024];else,list=nsub;end
 for n=list
  steps=[linspace(0,u,40)';u+(w-u)*(1:n)'/n];
  while true
   try
    dd=solve_pisa(cfg,D,t,L,struct('control','head_displacement','w_m',steps,'eccentricity_m',h));break
   catch ex
    idx=regexp(ex.message,'Newton.*path index (\d+)','tokens','once');
    if do_quad || isempty(idx) || str2double(idx{1})<=40 || extra(j)>=12,rethrow(ex);end
    m=str2double(idx{1});mid=(steps(m-1)+steps(m))/2;
    assert(mid>steps(m-1) && mid<steps(m))
    steps=[steps(1:m-1);mid;steps(m:end)];extra(j)=extra(j)+1;
   end
  end
  res=max(res,max(dd.response.relative_residual));
  assert(all(diff(dd.response.H_N)>0));
  fi=dd.response.H_N(40:end);wi=steps(40:end);na=length(wi);
  forces(j,:)=[fi(1) fi(end)];
  ctrl=max(ctrl,abs(fi(1+(2-j)*(na-1))/H-1));
  balance=max([balance abs(dd.force_balance_error_N/fi(end)) abs(dd.moment_balance_error_Nm/(h*fi(end)))]);
  if ~do_quad,break;end
  a=pisa_assemble(cfg,D,t,L);b=zeros(a.ndof,1);b(1:2)=[1;-h];
  K=zeros(na,1);
  for ii=1:na
   [~,J]=pisa_residual(cfg,a,D,dd.all_dofs(:,ii+39),fi(ii)*b);
   dir=a.S*((a.S'*J*a.S)\(a.S'*b));K(ii)=1/dir(1);
  end
  assert(all(isfinite(K)) && all(K>0));
  chord=(fi(end)-fi(1))/(w-u);
  direct_mean=integrate_mean(K);half_mean=integrate_mean(K(1:2:end));
  delta=abs(direct_mean-half_mean)/chord;err=abs(direct_mean/chord-1);
  if max(delta,err)<1e-3 || n==list(end)
   allpts=[allpts;table(repmat(name,na,1),(0:n)'/n,wi,fi,K,dd.response.relative_residual(40:end),'VariableNames',{'branch','position','v_m','force_N','tangent_N_per_m','residual'})];
   for intervals=2.^(3:round(log2(n)))
    a1=integrate_mean(K(1:n/intervals:end));a2=integrate_mean(K(1:2*n/intervals:end));
    levels=[levels;table(name,intervals,chord,a1,abs(a1/chord-1),abs(a1-a2)/chord,'VariableNames',{'branch','intervals','chord_N_per_m','mean_N_per_m','relative_error','relative_change'})];
   end
   break
  end
 end
end
assert(ctrl<1e-6 && balance<=1e-6 && res<cfg.relative_tolerance)
a=paired_factors(forces,u,w);
e=w/u-1;err=max(abs(a(:,1).*a(:,2)/e-1));
assert(err<=1e-5)
row=table(H,D,u,w,forces(1,1),forces(1,2),forces(2,1),forces(2,2),100*e,100*a(1,1),100*a(2,1),a(1,2),a(2,2),a(1,3),a(2,3),a(1,4),a(2,4),domain,ctrl,res,balance,err,...
 'VariableNames',{'H_N','D_m','vU_m','vF_m','HF_at_vU_N','HF_at_vF_N','HU_at_vU_N','HU_at_vF_N','bias_pct','rF_pct','rU_pct','aF','aU','secF_N_per_m','secU_N_per_m','chordF_N_per_m','chordU_N_per_m','in_domain','relative_control_error','max_residual','balance_error','relative_product_error'});
end
function z=paired_factors(press,u,w)
r=(press(2,:)./press(1,:)-1)';
c=(press(:,2)-press(:,1))/(w-u);
s=press(:,1)/u;
z=[r,s./c,s,c];
end
function val=integrate_mean(y)
n=numel(y)-1;assert(mod(n,2)==0)
val=(y(1)+y(end)+4*sum(y(2:2:n))+2*sum(y(3:2:n-1)))/(3*n);
end
function T=crossed(folder,mode)
T=table;
root=fileparts(fileparts(which('design_config')));
data=readtable(fullfile(root,'sources','design_benchmarks','published_design_curves.csv'),'TextType','string');
known=readtable(fullfile(root,'reference_results','response','response_factors.csv'),'TextType','string');
profiles=["Clay_D2","Sand_D2t_Dr55"];fixH=zeros(1,2);
for k=1:2
 [~,g]=design_config(profiles(k));
 [x,y]=published_curve(data,profiles(k),'3D','ult');
 fixH(k)=interp1(x,y,g(1)/10);
end
assert(fixH(1)==min(fixH));
for k=1:2
 [base,g]=design_config(profiles(k));d=g(1)*1.1;h=g(4);L=g(3);
 assert(g(1)==8.75 && h==87.5 && L==35)
 branches=["R","V"];if k==2,branches=["R","H","V"];end
 meshes=[40 80];
 for n=meshes
  c=base;c.n_elements=n;c.relative_tolerance=1e-9;
  for t=[.091 .150]
   geom=g;geom(2)=t;
   for a=branches
    match=nan;
    if a=="R"
     H=fixH(k);
    elseif a=="H"
     H=min(fixH);
    else
     c.soil_diameter_m=d;
     match=g(1)/20;
     ss=solve_pisa(c,d,t,L,struct('control','head_displacement','w_m',linspace(0,match,40)','eccentricity_m',h));
     H=ss.response.H_N(end);
     assert(all(diff(ss.response.H_N)>0) && ss.domain.all_in_domain);
    end
    [r,~,~,extra]=compare(c,geom,d,H,false,64);
    r.inserted_steps_F=extra(1);r.inserted_steps_U=extra(2);
    [alt,~,~]=compare(c,geom,d,H,false,16);
    f={'rF_pct','rU_pct','aF','aU','bias_pct'};
    r.continuation_change=max(abs(alt{1,f}./r{1,f}-1));
    assert(r.continuation_change<1e-5)
    assert(r.in_domain==alt.in_domain)
    if a=="V",assert(abs(r.vU_m/match-1)<1e-6);end
    if t==g(2) && a=="R"
      src=known(known.case_id==profiles(k) & known.elements==n & known.D_ratio==1.1 & known.load_fraction==1,:);
      assert(height(src)==1);
      f={'bias_pct','rF_pct','rU_pct','aF','aU'};
      assert(max(abs(r{1,f}./src{1,f}-1))<1e-6)
    end
    w=addvars(r,profiles(k),t,a,n,fixH(k),t==g(2) && a=="R",'Before',1,'NewVariableNames',{'profile','thickness_m','control','elements','original_reference_N','original_design_pair'});
    T=[T;w];
    fprintf('%s t=%.3f %s n=%d H=%.5f MN vU=%.6f vF=%.6f rF=%.5f gain=%.5f e=%.5f bounds=%i\n',profiles(k),t,a,n,H*1e-6,r.vU_m,r.vF_m,r.rF_pct,r.aF,r.bias_pct,r.in_domain);
   end
  end
 end
end
if strcmp(mode,'crossed'),assert(height(T)==20);else,assert(height(T)==4);end
writetable(T,fullfile(folder,'matched_controls.csv'));
end
