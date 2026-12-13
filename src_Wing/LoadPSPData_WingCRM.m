function [mesh,cp,meta] = LoadPSPData_WingCRM(gridFile,caseFiles,originInch)
% Read ASCII NASA Wing/Body PLOT3D and its paired ASCII PSP solutions.
% cp(:,k) follows mesh.vertices exactly. NaN denotes unmeasured pressure.
% Coordinates are transformed into the coordinate frame of the metric OBJ.
caseFiles = string(caseFiles(:));
validateattributes(originInch,{'numeric'},{'real','finite','row','numel',3});
grid = readNumbers(gridFile);
nBlocks = grid(1);
if nBlocks~=5 || numel(grid)<1+3*nBlocks
    error('WingCRM:PSPGrid','Expected the five-block NASA Wing/Body coordinate file.');
end
headerEnd = 1+3*nBlocks;
dims = reshape(grid(2:headerEnd),3,[]).';
if any(dims(:)~=fix(dims(:)) | dims(:)<1) || any(dims(:,3)~=1) || any(dims(:,1:2)<2,'all')
    error('WingCRM:PSPGrid','Expected two-dimensional PLOT3D blocks.');
end
pointCount = prod(dims,2);
triCount = 2*prod(dims(:,1:2)-1,2);
if numel(grid)~=headerEnd+3*sum(pointCount)
    error('WingCRM:PSPGrid','Coordinate count does not match the PLOT3D header.');
end
mesh.vertices = zeros(sum(pointCount),3);
mesh.faces = zeros(sum(triCount),3);
mesh.faceBlockID = zeros(sum(triCount),1);
mesh.vertexBlockID = zeros(sum(pointCount),1);
mesh.blockNames = ["fuselage";"nose";"inboard_wing";"main_wing";"wing_tip"];
meta.blockDimensions = dims;
meta.vertexRanges = [cumsum(pointCount)-pointCount+1,cumsum(pointCount)];
meta.faceRanges = [cumsum(triCount)-triCount+1,cumsum(triCount)];
meta.originInch = originInch;
meta.caseFiles = caseFiles;
at = headerEnd;
for block=1:nBlocks
    n = pointCount(block);
    vr = meta.vertexRanges(block,1):meta.vertexRanges(block,2);
    fr = meta.faceRanges(block,1):meta.faceRanges(block,2);
    mesh.vertices(vr,:) = (reshape(grid(at+(1:3*n)),n,3)-originInch)*.0254;
    mesh.vertexBlockID(vr) = block;
    ids = reshape(vr,dims(block,1),dims(block,2));
    a=ids(1:end-1,1:end-1); b=ids(2:end,1:end-1);
    c=ids(2:end,2:end); d=ids(1:end-1,2:end);
    mesh.faces(fr,:) = [a(:),b(:),c(:);a(:),c(:),d(:)];
    mesh.faceBlockID(fr) = block;
    at = at+3*n;
end
if ~all(isfinite(mesh.vertices(:)))
    error('WingCRM:PSPGrid','Nonfinite PLOT3D coordinates.');
end
cp = nan(size(mesh.vertices,1),numel(caseFiles));
meta.missingByBlock = zeros(nBlocks,numel(caseFiles));
for k=1:numel(caseFiles)
    sol = readNumbers(caseFiles(k));
    if numel(sol)~=headerEnd+4*nBlocks+5*sum(pointCount) || ...
            ~isequal(sol(1:headerEnd),grid(1:headerEnd))
        error('WingCRM:PSPSolution','Solution layout does not match the grid: %s.',caseFiles(k));
    end
    at = headerEnd;
    for block=1:nBlocks
        n = pointCount(block);
        vr = meta.vertexRanges(block,1):meta.vertexRanges(block,2);
        values = sol(at+4+(1:n));
        missing = values==9.999 | ~isfinite(values);
        values(missing)=NaN;
        cp(vr,k)=values;
        meta.missingByBlock(block,k)=nnz(missing);
        at=at+4+5*n;
    end
end
end

function values = readNumbers(file)
fid=fopen(file,'rt');
if fid<0, error('WingCRM:PSPFile','Cannot open %s.',file); end
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
values=fscanf(fid,'%f');
if isempty(values)
    error('WingCRM:PSPFile','Expected a formatted numeric file: %s.',file);
end
end
