function [T,B]=refine_forces(root,out)
folder=fileparts(mfilename('fullpath'));
if nargin<1,root=fileparts(folder);end
if nargin<2,out=fullfile(root,'outputs','refined_forces');end
if ~isfolder(out),mkdir(out);end
p=path;restorePath=onCleanup(@()path(p));
base=fullfile(root,'research_base','research');
addpath(fullfile(base,'code'),fullfile(base,'pisa_model'),'-begin');
bench=readtable(fullfile(base,'sources','design_benchmarks','published_design_curves.csv'),'TextType','string');
[x,y]=published_curve(bench,"Clay_D2",'3D','ult');
href=interp1(x,y,.875);
grid=[(256:384) (704:768)]'/64;
H=href*grid/20;
T=table;B=table;
for t=[.091 .150]
for sec=["thin_wall","exact_annulus"]
for mesh=[40 80]
 [rc,ec,fc,uc]=profile_contrasts("Clay_D2",t,sec,mesh,H);
 [rs,es,fs,us]=profile_contrasts("Sand_D2t_Dr55",t,sec,mesh,H);
 z=ones(numel(grid),1);
 T=[T;table(t*z,repmat(sec,size(grid)),mesh*z,grid,H/1e6,fc,uc,fs,us,rc,rs,ec,es,rc-rs,ec-es,'VariableNames',{'wall_m','section','elements','coarse_step','H_MN','vF_clay_m','vU_clay_m','vF_sand_m','vU_sand_m','rF_clay_pct','rF_sand_pct','bias_clay_pct','bias_sand_pct','force_difference_pp','bias_difference_pp'})];
 for quantity=["force","bias"]
  d=rc-rs;if quantity=="bias",d=ec-es;end
  ix=find((diff(grid)<.02)&(d(1:end-1).*d(2:end)<0));
  for j=ix'
   B=[B;table(t,sec,mesh,quantity,H(j)/1e6,H(j+1)/1e6,d(j),d(j+1),'VariableNames',{'wall_m','section','elements','quantity','lower_MN','upper_MN','difference_at_lower_pp','difference_at_upper_pp'})];
  end
 end
end
end
end
writetable(T,fullfile(out,'refined_responses.csv'));
writetable(B,fullfile(out,'sign_changes.csv'));
end

function [r,e,f,u]=profile_contrasts(id,t,sec,mesh,H)
[c,g]=design_config(id);c.section=char(sec);c.n_elements=mesh;
D=1.1*g(1);L=g(3);h=g(4);
[a,~,k]=unique([H;linspace(0,max(H),121)']);k=k(1:numel(H));
v=zeros(numel(H),2);
for j=1:2
 c.soil_diameter_m=g(1);if j==2,c.soil_diameter_m=D;end
 b=solve_pisa(c,D,t,L,struct('H_N',a,'M_Nm',-h*a));
 assert(b.domain.all_in_domain && all(diff(b.response.head_w_m)>0) && max(b.response.relative_residual)<c.relative_tolerance)
 v(:,j)=b.response.head_w_m(k);
end
f=v(:,1);u=v(:,2);
assert(all(f>u & f<g(1)/10 & u<D/10))
[w,~,k]=unique([u;linspace(0,max(u),121)']);k=k(1:numel(H));
c.soil_diameter_m=g(1);
b=solve_pisa(c,D,t,L,struct('control','head_displacement','w_m',w,'eccentricity_m',h));
assert(b.domain.all_in_domain && all(diff(b.response.H_N)>0) && max(b.response.relative_residual)<c.relative_tolerance)
r=100*(H./b.response.H_N(k)-1);
e=100*(f./u-1);
end
