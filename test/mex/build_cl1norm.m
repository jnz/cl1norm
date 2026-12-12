function build_cl1norm(outdir)
%BUILD_CL1NORM Compiles the cl1norm mex module.
%   BUILD_CL1NORM(OUTDIR) writes cl1norm.<mexext> into OUTDIR (default: the
%   build/ folder of the repository), next to a copy of src/cl1norm.m (its
%   help text). Works from any current folder, the sources are found
%   relative to this file.

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
if nargin < 1
    outdir = fullfile(root, 'build');
end
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

args = {'-O', '-outdir', outdir, '-output', 'cl1norm'};
if isunix && ~ismac
    % older releases pass -ansi to gcc, the sources are C99
    args = [args, {'CFLAGS=$CFLAGS -std=c99'}];
end

mex(args{:}, fullfile(root, 'src', 'cl1norm_mex.c'), ...
             fullfile(root, 'src', 'cl1norm.c'));
copyfile(fullfile(root, 'src', 'cl1norm.m'), outdir);
end
