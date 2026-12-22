function [data,info]=generate_data(c,phase,outdir)
root=fileparts(fileparts(mfilename('fullpath')));phys=fullfile(root,'physics');addpath(phys);
pc=static_config();pc.max_element_m=c.max_element_m;
if strcmp(phase,'formal'),roles={'development','calibration','test'};elseif strcmp(phase,'mechanism'),roles={};elseif strcmp(phase,'policy'),roles={'policy'};else,roles={phase};end
X=[];split=strings(0,1);
for r=1:numel(roles)
 role=roles{r};XX=stage.designs(c.sizes.(role),c.bounds,c.seeds.(role));X=[X;XX];split=[split;repmat(string(role),size(XX,1),1)];
end
if strcmp(phase,'mechanism')
 [d,t,l]=ndgrid(c.mechanism_grid.D_m,c.mechanism_grid.t_m,c.mechanism_grid.L_m);X=[d(:),t(:),l(:)];split=repmat("mechanism",size(X,1),1);
end
n=size(X,1);raw=nan(n,numel(c.model_modes),3);elapsed=nan(n,numel(c.model_modes));iterations=elapsed;failures=strings(n,numel(c.model_modes));
total=tic;
for i=1:n
 for a=1:numel(c.model_modes)
  mode=c.model_modes{a};
   rt=tic;vals=nan(size(c.loads_N_Nm,1),3);it=0;status=true;msgs=strings(0);records=cell(size(c.loads_N_Nm,1),1);
   for j=1:size(c.loads_N_Nm,1)
    pp=pc;pp.H_N=c.loads_N_Nm(j,1);pp.M_Nm=c.loads_N_Nm(j,2);
    try
     q=solve_static(pp,X(i,1),X(i,2),X(i,3),mode);records{j}=q;
     if ~q.converged || any(~isfinite([q.rotation_rad q.displacement_m q.max_stress_Pa])),status=false;msgs(end+1)="nonconverged or invalid";else,vals(j,:)=[abs(q.rotation_rad),abs(q.displacement_m),q.max_stress_Pa];end
     it=it+q.iterations;
    catch err,status=false;msgs(end+1)=string(err.identifier)+": "+string(err.message);records{j}=struct('error',char(msgs(end)));end
   end
   result=struct('responses',max(vals,[],1),'case_responses',vals,'iterations',it,'seconds',toc(rt),'success',status,'failure_messages',{cellstr(msgs)},'case_records',{records});
  if result.success,raw(i,a,:)=result.responses;else,failures(i,a)=strjoin(string(result.failure_messages),'; ');end
  elapsed(i,a)=result.seconds;iterations(i,a)=result.iterations;
 end
 if mod(i,20)==0||i==n,fprintf('Static %s %d/%d completed, wall %.2f s\n',phase,i,n,toc(total));end
end
limits=[c.rotation_limit_rad*ones(n,1),X(:,3)*c.displacement_length_ratio,c.stress_limit_Pa*ones(n,1)];U=raw./reshape(limits,n,1,3);
data=struct('X',X,'low',squeeze(U(:,1,:)),'reference',squeeze(U(:,4,:)),'responses',raw,'utilization_all',U,...
 'limits',limits,'mass',c.density_kg_m3*pi.*(X(:,1).^2-(X(:,1)-2*X(:,2)).^2)/4.*X(:,3),...
 'split',split,'group',(1:n)','elapsed',elapsed,'model_modes',{c.model_modes});
data.split(data.split=="development")="dev";data.split(data.split=="calibration")="cal";
info=struct('geometries',n,'invalid_model_rows',nnz(strlength(failures)>0));
save(fullfile(outdir,['data_' phase '.mat']),'data','-v7');
T=table(data.group,split,X(:,1),X(:,2),X(:,3),data.mass,'VariableNames',{'geometry_id','split','D_m','t_m','L_m','mass_kg'});
for a=1:4,for j=1:3,T.([c.model_modes{a} '_q' num2str(j)])=raw(:,a,j);T.([c.model_modes{a} '_util' num2str(j)])=U(:,a,j);end,end
writetable(T,fullfile(outdir,['data_' phase '.csv']));
end
