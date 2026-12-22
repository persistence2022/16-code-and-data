function [T,U]=load_intervals(root,out)
if nargin<1, root=fileparts(fileparts(mfilename('fullpath'))); end
if nargin<2, out=fileparts(mfilename('fullpath')); end
r=fullfile(root,'research_base','research'); p=path; restore=onCleanup(@()path(p));
addpath(fullfile(r,'code'),fullfile(r,'pisa_model'),'-begin');
T=table;
for profile=["Clay_D2","Sand_D2t_Dr55"]
 [base,g]=design_config(profile);
 for sec=["thin_wall","exact_annulus"]
  for n=[40 80]
   for t=[.091 .150]
    d=1.1*g(1); L=g(3); h=g(4); vlim=L/500;
    c=base; c.section=char(sec); c.n_elements=n;
    HF=nan; HU=nan;
    for j=1:2
     if j==1, c.soil_diameter_m=g(1); else, c.soil_diameter_m=d; end
     a=solve_pisa(c,d,t,L,struct('control','head_displacement','w_m',linspace(0,vlim,121)','eccentricity_m',h));
     assert(a.domain.all_in_domain && all(diff(a.response.H_N)>0))
     if j==1, HF=a.response.H_N(end)/1e6; else, HU=a.response.H_N(end)/1e6; end
    end
    T=[T; table(profile,sec,n,t,vlim,HF,HU,HU-HF,'VariableNames',{'profile','section','elements','t_m','v_limit_m','H_frozen_MN','H_updated_MN','width_MN'})];
   end
  end
 end
end
writetable(T,fullfile(out,'displacement_limits.csv'));
q=fullfile(r,'reference_results','response');
z=readtable(fullfile(q,'response_factors.csv'),'TextType','string');
k=readtable(fullfile(q,'tangent_samples.csv'),'TextType','string');
U=z(z.elements==40,{'case_id','D_ratio','load_fraction','in_domain','H_N','HF_at_vU_N','vU_m','bias_pct'});
a=zeros(height(U),1);
for j=1:height(U)
 s=k(k.case_id==U.case_id(j)&k.D_ratio==U.D_ratio(j)&k.load_fraction==U.load_fraction(j)&k.branch=="Frozen"&k.position==0,:);
 assert(height(s)==1)
 a(j)=s.tangent_N_per_m;
end
U.tangent_N_per_m=a;
U.local_pct=100*(U.H_N-U.HF_at_vU_N)./(a.*U.vU_m);
U.relative_error_pct=100*(U.local_pct./U.bias_pct-1);
writetable(U,fullfile(out,'initial_tangent.csv'));
end
