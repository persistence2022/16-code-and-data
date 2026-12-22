function z=compare_nominal_channels(out)
root=fileparts(fileparts(mfilename('fullpath')));
T=readtable(fullfile(root,'reference_results','mechanisms','adjoint_derivatives.csv'),'TextType','string');
T=T(T.relative_step==1e-4,:);assert(height(T)==12);
z=table;
for i=1:height(T)
 a=T(i,:);c=a.case_id;[cfg,g]=design_config(c);D=g(1);t=g(2);L=g(3);h=g(4);H=a.H_N;
 hs=linspace(0,H,40)';q=solve_pisa(cfg,D,t,L,struct('H_N',hs,'M_Nm',-h*hs));
 b=pisa_assemble(cfg,D,t,L);w=b.weights;f=q.profile.p_N_per_m;m=q.profile.m_N;
 Hb=q.base_reactions(1);Mb=q.base_reactions(2);
 forces=[w'*f Hb]/H;
 moments=[w'*(b.zq_m.*f) w'*m L*Hb Mb]/(-H*h);
 derivatives=[a.p_derivative a.m_derivative a.HB_derivative a.MB_derivative]/a.soil_derivative;
 diff=abs(q.all_dofs(1,end)/a.w_m-1);
 assert(diff<1e-7 && abs(sum(forces)-1)<1e-6 && abs(sum(moments)-1)<1e-6 && abs(sum(derivatives)-1)<1e-7);
 z=[z;table(c,a.load_fraction,H,a.w_m/D,100*forces(1),100*forces(2),100*moments(1),100*moments(2),100*moments(3),100*moments(4),100*derivatives(1),100*derivatives(2),100*derivatives(3),100*derivatives(4),diff,...
 'VariableNames',{'case_id','load_fraction','H_N','v_over_D','force_p_pct','force_HB_pct','moment_p_pct','moment_m_pct','moment_HB_pct','moment_MB_pct','sensitivity_p_pct','sensitivity_m_pct','sensitivity_HB_pct','sensitivity_MB_pct','relative_state_difference'})];
end
writetable(z,fullfile(out,'matched_channels.csv'));
end
