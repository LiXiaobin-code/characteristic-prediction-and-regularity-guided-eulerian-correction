function build_mex
% CPU kernels used in the numerical experiments. MATLAB R2024a, MSVC x64.
root=fileparts(mfilename('fullpath'));
if ~ispc || ~strcmp(mexext,'mexw64')
    error('The supplied compiler options target MSVC on Windows x64.')
end
lib=fullfile(matlabroot,'extern','lib','win64','microsoft');
blas=fullfile(lib,'libmwblas.lib');
lapack=fullfile(lib,'libmwlapack.lib');
circle=fullfile(root,'Circle','private');
ellipse=fullfile(root,'Ellipse','private');
common=fullfile(root,'common');
cyclide=fullfile(root,'Cyclide','private');
flags='COMPFLAGS=$COMPFLAGS /fp:precise';
parallel=[flags ' /openmp'];
strict='COMPFLAGS=$COMPFLAGS /openmp /arch:AVX2 /fp:strict';
compile(circle,'native20_mex',flags,blas)
compile(circle,'feet20_mex',flags)
compile(circle,'weak20_mex',flags)
compile(ellipse,'ellipse_foot_mex',parallel)
compile(ellipse,'detector_mex',flags,blas)
compile(ellipse,'bg_weak_mex',flags)
compile(common,'support_batch',parallel)
compile(common,'curve40_mex',strict)
compile(cyclide,'cardinal_batch',strict,lapack)
rehash
end

function compile(folder,name,flags,varargin)
% Compile outside the checkout so the linker sees short file names.
tmp=tempname;
mkdir(tmp)
src=[name '.cpp']; binary=[name '.' mexext];
copyfile(fullfile(folder,src),fullfile(tmp,src))
previous=pwd;
restore=onCleanup(@() cd(previous));
cd(tmp)
mex('-R2018a','-O',flags,src,varargin{:})
% Install the compiled bytes without inheriting temporary file attributes.
fid=fopen(binary,'rb');
assert(fid>=0,'Missing compiler output for %s.',name)
bytes=fread(fid,Inf,'*uint8');
fclose(fid);
assert(~isempty(bytes),'Empty compiler output for %s.',name)
fid=fopen(fullfile(folder,binary),'wb');
assert(fid>=0,'Cannot install %s. Close any active MEX file first.',binary)
n=fwrite(fid,bytes,'uint8');
status=fclose(fid);
assert(status==0 && n==numel(bytes),'Incomplete write of %s.',binary)
delete(binary)
delete(src)
clear restore
rmdir(tmp)
end
