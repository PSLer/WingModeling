clear all; clc;
addpath('./src_Wing/');
Data_GlobalVariables;
outPath_ = './out/';  %recommend to use absolute path direction
if ~exist(outPath_, 'dir'), mkdir(outPath_); end

%%1. Load Triangular Surface Mesh (.ply)
inputSurfaceTriMesh_ = LoadTriFaceMesh_objFormat_WingCRM('./data/CRM_WB_half_wing_000_RAW.obj');	
Vis_DrawTriMesh(inputSurfaceTriMesh_, 1, 'faceGroups');

%%2. Voxelizing
[voxelizedModel, quadSurfaceMeshOnCartesianGrid_] = VoxelizeDomain_WingCRM(1900, [1 1 1]);
% figure; Vis_DrawTriMesh(quadSurfaceMeshOnCartesianGrid_,1,[]);

%%2.1 Project the native voxel quads onto the triangle surface (Bukenberger et al.)
[quadSurfaceMeshOnCartesianGridMorphed_, projectionInfo] = ProjectVoxelQuads_WingCRM( ...
    quadSurfaceMeshOnCartesianGrid_, inputSurfaceTriMesh_, meshHierarchy_, nodeCoords_);
fprintf('Projection hits: %d / %d. Affected hexes: %d.\n', ...
    nnz(projectionInfo.targetTriangle), numel(projectionInfo.targetTriangle), numel(projectionInfo.elementIDs));
fprintf('Min det(J)/det(J0): %.4g. Min scaled Jacobian: %.4g. Nonpositive hexes: %d.\n', ...
    min([Inf; projectionInfo.jacobianRatio]), min([Inf; projectionInfo.scaledJacobian]), ...
    nnz(projectionInfo.jacobianRatio<=0));
% figure; Vis_DrawTriMesh(quadSurfaceMeshOnCartesianGridMorphed_,0,[]); title('Morphed Cartesian Grid');

%%3. Applied loads (Mach 0.85, angles of attack 0 and 4 degrees)
% ISA reference dynamic pressure at 10,700 m. Override if needed.
%%3.1 Load .p3d, .c3d data and visual check
% Same inch origin as the comment in CRM_WB_half_wing_000.obj.
pspOriginInch = [993.36176422525671 121 120.0556458883249];
[originalSurfaceTriMeshFrom_p3d_, pressureCp, pspInfo] = LoadPSPData_WingCRM( ...
	'./data/CRM_WB.formatted.p3d', ["./data/003501.c3d","./data/003509.c3d"], pspOriginInch);
%%3.2 Convert pressure data to nodal force data on originalSurfaceTriMeshFrom_p3d_
qInf = .5*1.4*.85^2*101325*(1-.0065*10700/288.15)^(9.80665/(287.05287*.0065));
[pspNodalLoads, pspLoadInfo] = IntegratePSPNodalLoads_WingCRM(originalSurfaceTriMeshFrom_p3d_, pressureCp, qInf, [0 4]);
aLoads_aa_0_original = pspNodalLoads(:,:,1);
aLoads_aa_4_original = pspNodalLoads(:,:,2);
% Use the original viewer and the same color range for both Fz plots.
pspWingMesh_.vertices = originalSurfaceTriMeshFrom_p3d_.vertices ;
pspWingMesh_.faces = originalSurfaceTriMeshFrom_p3d_.faces(originalSurfaceTriMeshFrom_p3d_.faceBlockID>=3,:);
if 1
	figure;
	subplot(2,4,1); Vis_DrawPSPData_WingCRM(pspWingMesh_, pressureCp(:,1)); title('Pressure Coefficient at AA-0');
	subplot(2,4,2); Vis_DrawPSPData_WingCRM(pspWingMesh_, pspNodalLoads(:,1,1)); title('Equivalent Nodal Loads at AA-0 in X-Dir');
	subplot(2,4,3); Vis_DrawPSPData_WingCRM(pspWingMesh_, pspNodalLoads(:,2,1)); title('Equivalent Nodal Loads at AA-0 in Y-Dir');
	subplot(2,4,4); Vis_DrawPSPData_WingCRM(pspWingMesh_, pspNodalLoads(:,3,1)); title('Equivalent Nodal Loads at AA-0 in Z-Dir');
	subplot(2,4,5); Vis_DrawPSPData_WingCRM(pspWingMesh_, pressureCp(:,2)); title('Pressure Coefficient at AA-4');
	subplot(2,4,6); Vis_DrawPSPData_WingCRM(pspWingMesh_, pspNodalLoads(:,1,2)); title('Equivalent Nodal Loads at AA-4 in X-Dir');
	subplot(2,4,7); Vis_DrawPSPData_WingCRM(pspWingMesh_, pspNodalLoads(:,2,2)); title('Equivalent Nodal Loads at AA-4 in Y-Dir');
	subplot(2,4,8); Vis_DrawPSPData_WingCRM(pspWingMesh_, pspNodalLoads(:,3,2)); title('Equivalent Nodal Loads at AA-4 in Z-Dir');
	
	figure; ShowLoadingCondition_originalMesh(pspWingMesh_, pspNodalLoads(:,:,1), 5); title('Load vector at AA-0');
	figure; ShowLoadingCondition_originalMesh(pspWingMesh_, pspNodalLoads(:,:,2), 5); title('Load vector at AA-4');
end


%%3.3 Transfer pressureCp from originalSurfaceTriMeshFrom_p3d_ to inputSurfaceTriMesh_
if 1
	pspMapOptions.Refinement = 1;
	pspMapOptions.MomentOrigin = pspLoadInfo.momentOrigin;
	[pspTargetNodalLoads, pspTargetInfo] = MapPSPToTriSurface_WingCRM( ...
		originalSurfaceTriMeshFrom_p3d_, pressureCp, ...
		inputSurfaceTriMesh_, qInf, [0 4], pspMapOptions);
	inputMeshCompact.faces = inputSurfaceTriMesh_.faces;
	inputMeshCompact.vertices = inputSurfaceTriMesh_.vertices;
	figure;
	subplot(2,4,1); Vis_DrawPSPData_WingCRM(pspWingMesh_, pressureCp(:,1)); title('Pressure Coefficient at AA-0');
	subplot(2,4,2); Vis_DrawPSPData_WingCRM(inputMeshCompact, pspTargetNodalLoads(:,1,1)); title('Fx at AA-0 on Input Mesh');
	subplot(2,4,3); Vis_DrawPSPData_WingCRM(inputMeshCompact, pspTargetNodalLoads(:,2,1)); title('Fy at AA-0 on Input Mesh');
	subplot(2,4,4); Vis_DrawPSPData_WingCRM(inputMeshCompact, pspTargetNodalLoads(:,3,1)); title('Fz at AA-0 on Input Mesh');
	subplot(2,4,5); Vis_DrawPSPData_WingCRM(pspWingMesh_, pressureCp(:,2)); title('Pressure Coefficient at AA-4');
	subplot(2,4,6); Vis_DrawPSPData_WingCRM(inputMeshCompact, pspTargetNodalLoads(:,1,2)); title('Fx at AA-4 on Input Mesh');
	subplot(2,4,7); Vis_DrawPSPData_WingCRM(inputMeshCompact, pspTargetNodalLoads(:,2,2)); title('Fy at AA-4 on Input Mesh');
	subplot(2,4,8); Vis_DrawPSPData_WingCRM(inputMeshCompact, pspTargetNodalLoads(:,3,2)); title('Fz at AA-4 on Input Mesh');

	% aLoads_aa_0_Tri = pspTargetNodalLoads(:,:,1);
	% aLoads_aa_4_Tri = pspTargetNodalLoads(:,:,2);
	% fzLimitTri = max(eps,max(abs(pspTargetNodalLoads(:,3,:)),[],'all'));
	% figure; Vis_DrawTriMesh(inputSurfaceTriMesh_,0,aLoads_aa_0_Tri(:,3));
	% clim([-fzLimitTri fzLimitTri]); colorbar; title('Final OBJ nodal F_z (N), 0 deg');
	% figure; Vis_DrawTriMesh(inputSurfaceTriMesh_,0,aLoads_aa_4_Tri(:,3));
	% clim([-fzLimitTri fzLimitTri]); colorbar; title('Final OBJ nodal F_z (N), 4 deg');
	% disp(table([0;4],pspLoadInfo.liftN/1000,pspTargetInfo.liftN/1000,100*pspTargetInfo.coverage, ...
		% 'VariableNames',{'AoA_deg','OriginalLift_kN','FinalLift_kN','MeasuredArea_pct'}));
end


%%3.4 Data Transfer from originalSurfaceTriMeshFrom_p3d_ to quadSurfaceMeshOnCartesianGrid_ (quadSurfaceMeshOnCartesianGridMorphed_)
quadPSPOptions.Order = 2;
quadPSPOptions.MomentOrigin = pspLoadInfo.momentOrigin;
[quadNodalLoads,quadPSPInfo] = IntegratePSPOnVoxelQuads_WingCRM(originalSurfaceTriMeshFrom_p3d_, pressureCp, ...
	inputSurfaceTriMesh_, quadSurfaceMeshOnCartesianGrid_, voxelizedModel, bBox_, qInf, [0 4], quadPSPOptions);
sQuadMeshCompact.faces = quadSurfaceMeshOnCartesianGrid_.faces;
sQuadMeshCompact.vertices = quadSurfaceMeshOnCartesianGrid_.vertices;
if 0
	figure;
	subplot(2,4,1); Vis_DrawPSPData_WingCRM(pspWingMesh_, pressureCp(:,1)); title('Pressure Coefficient at AA-0');
	subplot(2,4,2); Vis_DrawPSPData_WingCRM(sQuadMeshCompact, quadNodalLoads(:,1,1)); title('Fx at AA-0 on Sim Mesh');
	subplot(2,4,3); Vis_DrawPSPData_WingCRM(sQuadMeshCompact, quadNodalLoads(:,2,1)); title('Fy at AA-0 on Sim Mesh');
	subplot(2,4,4); Vis_DrawPSPData_WingCRM(sQuadMeshCompact, quadNodalLoads(:,3,1)); title('Fz at AA-0 on Input Mesh');
	subplot(2,4,5); Vis_DrawPSPData_WingCRM(pspWingMesh_, pressureCp(:,2)); title('Pressure Coefficient at AA-4');
	subplot(2,4,6); Vis_DrawPSPData_WingCRM(sQuadMeshCompact, quadNodalLoads(:,1,2)); title('Fx at AA-4 on Sim Mesh');
	subplot(2,4,7); Vis_DrawPSPData_WingCRM(sQuadMeshCompact, quadNodalLoads(:,2,2)); title('Fy at AA-4 on Sim Mesh');
	subplot(2,4,8); Vis_DrawPSPData_WingCRM(sQuadMeshCompact, quadNodalLoads(:,3,2)); title('Fz at AA-4 on Sim Mesh');		
end

%%3.5 engine loads (later consideration)
engine.centerXY = [7.35 6.62];       % Attachment footprint center (m).
engine.halfWidthXY = [.40 .45];      % 0.80 x 0.90 m in the wing planform.
engine.massKg = 8761;               % GE90-115B dry mass.
engine.thrustN = 513950;              % Assumed per-engine cruise thrust.
engine.thrustDir = [-1 0 0];        % Body-frame engine axis.
engine.cgOffset = [0 0 0];          % Relative to attachment center (m).
engine.thrustOffset = [0 0 0];      % Relative to attachment center (m).
[loadEngine,engineLoadInfo] = AssembleEngineLoad_WingCRM( ...
	quadSurfaceMeshOnCartesianGrid_,meshHierarchy_.nodesOnBoundary,engine);
		

%%3.6 assemble loadingCond_
loadingCond_ = struct('arr', []); loadingCond_ = repmat(loadingCond_,size(quadNodalLoads,3),1);
boundaryNodeIDs = double(meshHierarchy_.nodesOnBoundary(:));
for ii=1:size(quadNodalLoads,3)
	iLoadVec = quadNodalLoads(:,:,ii);
	iLoadVecState = [abs(iLoadVec(:,1))<eps abs(iLoadVec(:,2))<eps abs(iLoadVec(:,3))<eps];
	inactiveLoadState = all(iLoadVecState,2);
	loadingCond_(ii).arr = [boundaryNodeIDs iLoadVec]; 
	loadingCond_(ii).arr(inactiveLoadState,:) = [];
end
loadingCond_(end+1).arr = loadEngine;

if 1
	%%show loads
	figure;
	subplot(1,3,1); ShowLoadingCondition_simMesh(sQuadMeshCompact, loadingCond_(1), 500);
	subplot(1,3,2); ShowLoadingCondition_simMesh(sQuadMeshCompact, loadingCond_(2), 500);
	subplot(1,3,3); ShowLoadingCondition_simMesh(sQuadMeshCompact, loadingCond_(3), 10);
end

%%3.7 Setup Fixations
if 1
	xStart = 0.80; xEnd = 8.85; 
	xStart = 0.88; xEnd = 8.70; %%Raw
	fixingCond_ = ApplyFixation(xStart, xEnd);
end


%%3.8 Setup Passive elements
if 1
	passiveElements_ = SetPassiveElements(loadingCond_(1).arr);
end


% Lower-wing PSP gap next to the root. Window is in physical metres.
if 0
	rootGapXY = [0.08 0; 1.50 1.35];
	rootGapFaces = find(quadPSPInfo.faceLowerMissingAreaM2(:,2)>0);
	gapFaces = quadSurfaceMeshOnCartesianGrid_.faces(rootGapFaces,:);
	inRootGap = true(numel(rootGapFaces),1);
	for axis = 1:2
		bounds = reshape(quadSurfaceMeshOnCartesianGrid_.vertices(gapFaces(:),axis),size(gapFaces));
		inRootGap = inRootGap & max(bounds,[],2)>rootGapXY(1,axis) ...
							& min(bounds,[],2)<rootGapXY(2,axis);
	end
	rootGapFaces = rootGapFaces(inRootGap);
	rootGapOwners = quadSurfaceMeshOnCartesianGrid_.ownerElementIDs(rootGapFaces);
	rootGapPassiveElements = setdiff(rootGapOwners,passiveElements_);
	passiveElements_ = union(passiveElements_,rootGapPassiveElements);
	passiveElements_ = sort(passiveElements_);
	disp(['Passive ratio: ', sprintf('%f', numel(passiveElements_)/meshHierarchy_.numElements)]);
end


%% Check FEM model
if 1
	figure; ShowFEModel();
end



%%4.0 Port *.TopVoxel
if 0
	testLoad = loadingCond_(2);
	[~, overlapednodes] = intersect(testLoad.arr(:,1), loadingCond_(3).arr(:,1));
	testLoad.arr(overlapednodes,2:4) = testLoad.arr(overlapednodes,2:4) + loadingCond_(3).arr(:,2:4);
	% ExportTopVoxels_WingCRM('./out/WingCRM_R3800_e8x8x8mm_aa4.TopVoxel', loadingCond_(2));
end
