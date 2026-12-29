clear all; clc;

addpath('./src_Wing/');
Data_GlobalVariables;
outPath_ = './out/';  %recommend to use absolute path direction
if ~exist(outPath_, 'dir'), mkdir(outPath_); end
inputSurfaceTriMesh_ = LoadTriFaceMesh_objFormat_WingCRM('./data/Wing_CRM_L24_9854.obj');	%%to get bBox_: Wing_CRM_L26_08 or Wing_CRM_L24_9854

fid = fopen('./out/Result_OptimizedStructDesign_00300.bin', 'rb');
nely_    = fread(fid, 1, 'int64');
nelx_    = fread(fid, 1, 'int64');
nelz_    = fread(fid, 1, 'int64');
nActive = fread(fid, 1, 'int64');
solidVoxels = fread(fid, double(nActive), 'int64');
densityLayout = fread(fid, double(nActive), 'single');
fclose(fid);

threshold = 0.5;
numALlVoxels = nely_*nelx_*nelz_;
volumeDesign = zeros(numALlVoxels,1, 'single');
validDesign = densityLayout>=threshold;
volumeDesign(solidVoxels(validDesign)) = densityLayout(validDesign);
volumeDesign = reshape(volumeDesign, nely_, nelx_, nelz_);

if 1
    volumeDomain = zeros(numALlVoxels,1,'single');
    volumeDomain(solidVoxels) = 1;
    volumeDomain = reshape(volumeDomain, nely_, nelx_, nelz_);
    tRatio = 0.2;
    for col=1:nelx_
    	for row=1:nely_
    		voxsZ = volumeDomain(row,col,:);
    		tmpArr = squeeze(voxsZ);
    		non0s = find(tmpArr>0);
    		if isempty(non0s)
    			continue;
    		end
    		%
            cutPot = round(non0s(1)*tRatio+non0s(end)*(1-tRatio));
            volumeDesign(row,col,cutPot:end)=0;
    	end
    end
end

boundaryMeshQuad = GenerateCartesianMesh3D_WingCRM(volumeDesign);
figure; Vis_DrawTriMesh(boundaryMeshQuad,0,[]); view(20,20); lighting gouraud; light; light('position', [1 0 0]);

%%write to .stl
boundaryMeshTri = boundaryMeshQuad;
boundaryMeshTri.faces = boundaryMeshQuad.faces(:, [1 2 3 3 4 1])';
boundaryMeshTri.faces = reshape(boundaryMeshTri.faces,3,2*size(boundaryMeshQuad.faces,1))';
TR = triangulation(boundaryMeshTri.faces, double(boundaryMeshTri.vertices));
stlwrite(TR, strcat(outPath_, 'design.stl'), 'binary');