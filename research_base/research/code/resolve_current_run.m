function [runDir,meta,resolution]=resolve_current_run(pointer,projectRoot)
if nargin<2,projectRoot=fileparts(fileparts(mfilename('fullpath')));end
meta=jsondecode(fileread(pointer));
runDir=fullfile(projectRoot,meta.run_relative);
assert(isfolder(runDir),'Model:MissingFolder','Result directory missing %s',runDir);
meta.run=runDir;resolution='relative';
end
