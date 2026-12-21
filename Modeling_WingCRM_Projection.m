clear all; clc;
addpath('./src_Wing/');
Data_GlobalVariables;
outPath_ = './out/';  %recommend to use absolute path direction
if ~exist(outPath_, 'dir'), mkdir(outPath_); end

%%1. Load Triangular Surface Mesh (.ply)
inputSurfaceTriMesh_ = LoadTriFaceMesh_objFormat_WingCRM('./data/CRM_WB_half_wing_000_RAW.obj');	
Vis_DrawTriMesh(inputSurfaceTriMesh_, 1, 'faceGroups');

%%2. Voxelizing
[voxelizedModel, quadSurfaceMeshOnCartesianGrid_] = VoxelizeDomain_WingCRM(3800, [1 1 1]);
% figure; Vis_DrawTriMesh(quadSurfaceMeshOnCartesianGrid_,1,[]);

%%2.1 Project the native voxel quads onto the triangle surface (refer to [Buckenbuger2025CGF] paper)
if 0
	projectionOptions.QualityMode = 'surface';
	% For volume checks:
	% global nodeCoords_ meshHierarchy_;
	% projectionOptions.QualityMode = 'volume';
	% projectionOptions.Volume = struct('nodeCoords',nodeCoords_, 'meshHierarchy',meshHierarchy_);
	[quadSurfaceMeshOnCartesianGridMorphed_, projectionInfo] = MorpheQuadSurfaceMesh_WingCRM( ...
		inputSurfaceTriMesh_, quadSurfaceMeshOnCartesianGrid_, projectionOptions);
	figure; Vis_DrawTriMesh(quadSurfaceMeshOnCartesianGridMorphed_,0,double(projectionInfo.status)); title('2.1 Projected quadrilateral boundary');
end


%%3. Applied loads (Mach 0.85, angles of attack 0 and 4 degrees)
% ISA reference dynamic pressure at 10,700 m. Override if needed.
%%3.1 Load .p3d, .c3d data and visual check
% Same inch origin as the comment in CRM_WB_half_wing_000.obj.
pspOriginInch = [993.36176422525671 121 120.0556458883249];
[originalSurfaceTriMeshFrom_p3d_, pressureCp, pspInfo] = LoadPSPData_WingCRM( ...
    './data/CRM_WB.formatted.p3d', ["./data/003501.c3d","./data/003509.c3d"], pspOriginInch);
pressure_aa_0 = pressureCp(:,1);
pressure_aa_4 = pressureCp(:,2);
% Vis_DrawPSPData_WingCRM(originalSurfaceTriMeshFrom_p3d_,pressureCp,[0 4]);

%%3.2 Convert pressure data to nodal force data on originalSurfaceTriMeshFrom_p3d_
qInf = .5*1.4*.85^2*101325*(1-.0065*10700/288.15)^(9.80665/(287.05287*.0065));
[pspNodalLoads, pspLoadInfo] = IntegratePSPNodalLoads_WingCRM(originalSurfaceTriMeshFrom_p3d_, [pressure_aa_0 pressure_aa_4], qInf, [0 4]);
aLoads_aa_0_original = pspNodalLoads(:,:,1);
aLoads_aa_4_original = pspNodalLoads(:,:,2);
% Use the original viewer and the same color range for both Fz plots.
pspWingMesh = originalSurfaceTriMeshFrom_p3d_;
pspWingMesh.faces = pspWingMesh.faces(pspWingMesh.faceBlockID>=3,:);
% The visualizer uses vertices and faces; original node IDs stay aligned.
fzLimit = max(eps,max(abs(pspNodalLoads(:,3,:)),[],'all'));
figure; Vis_DrawTriMesh(pspWingMesh,0,aLoads_aa_0_original(:,3));
clim([-fzLimit fzLimit]); colorbar; title('Original PSP nodal F_z (N), 0 deg');
figure; Vis_DrawTriMesh(pspWingMesh,0,aLoads_aa_4_original(:,3));
clim([-fzLimit fzLimit]); colorbar; title('Original PSP nodal F_z (N), 4 deg');
disp(table(pspLoadInfo.anglesDeg,pspLoadInfo.forceN(:,3)/1000,pspLoadInfo.liftN/1000, ...
    100*pspLoadInfo.coverage,'VariableNames',{'AoA_deg','HalfWingFz_kN','HalfWingLift_kN','MeasuredArea_pct'}));

%%3.3 Transfer aLoads_aa_0_original and aLoads_aa_4_original from originalSurfaceTriMeshFrom_p3d_ to inputSurfaceTriMesh_
if 0
	pspMapOptions.Refinement = 1;
	pspMapOptions.MomentOrigin = pspLoadInfo.momentOrigin;
	[pspTargetNodalLoads, pspTargetInfo] = MapPSPToTriSurface_WingCRM( ...
		originalSurfaceTriMeshFrom_p3d_, [pressure_aa_0 pressure_aa_4], ...
		inputSurfaceTriMesh_, qInf, [0 4], pspMapOptions);
	aLoads_aa_0_Tri = pspTargetNodalLoads(:,:,1);
	aLoads_aa_4_Tri = pspTargetNodalLoads(:,:,2);
	fzLimitTri = max(eps,max(abs(pspTargetNodalLoads(:,3,:)),[],'all'));
	figure; Vis_DrawTriMesh(inputSurfaceTriMesh_,0,aLoads_aa_0_Tri(:,3));
	clim([-fzLimitTri fzLimitTri]); colorbar; title('Final OBJ nodal F_z (N), 0 deg');
	figure; Vis_DrawTriMesh(inputSurfaceTriMesh_,0,aLoads_aa_4_Tri(:,3));
	clim([-fzLimitTri fzLimitTri]); colorbar; title('Final OBJ nodal F_z (N), 4 deg');
	disp(table([0;4],pspLoadInfo.liftN/1000,pspTargetInfo.liftN/1000,100*pspTargetInfo.coverage, ...
		'VariableNames',{'AoA_deg','OriginalLift_kN','FinalLift_kN','MeasuredArea_pct'}));
end


%%3.4 Data Transfer from originalSurfaceTriMeshFrom_p3d_ to quadSurfaceMeshOnCartesianGrid_
quadPSPOptions.Order = 2;
quadPSPOptions.MomentOrigin = pspLoadInfo.momentOrigin;
[quadNodalLoads,quadPSPInfo] = IntegratePSPOnVoxelQuads_WingCRM( ...
    originalSurfaceTriMeshFrom_p3d_, [pressure_aa_0 pressure_aa_4], ...
    inputSurfaceTriMesh_, quadSurfaceMeshOnCartesianGrid_, voxelizedModel, bBox_, ...
    qInf, [0 4], quadPSPOptions);
aLoads_aa_0_Actual = quadNodalLoads(:,:,1);
aLoads_aa_4_Actual = quadNodalLoads(:,:,2);
quadFz = reshape(quadNodalLoads(:,3,:),[],2);
quadTractionZ = quadFz./quadPSPInfo.nodeAreaM2;
quadTractionZ(quadPSPInfo.nodeAreaM2==0)=NaN;
forceLimit = max(eps,max(abs(quadFz),[],'all'));
tractionLimit = max(eps,max(abs(quadTractionZ),[],'all','omitnan'));
% for k=1:2
    % figure; Vis_DrawTriMesh(quadSurfaceMeshOnCartesianGrid_,0,quadFz(:,k));
    % clim([-forceLimit forceLimit]); colorbar;
    % title(sprintf('3.4 Voxel nodal F_z (N), %d deg',4*(k-1)));
    % figure; Vis_DrawTriMesh(quadSurfaceMeshOnCartesianGrid_,0,quadTractionZ(:,k));
    % clim([-tractionLimit tractionLimit]); colorbar;
    % title(sprintf('3.4 Voxel F_z / loaded nodal area (Pa), %d deg',4*(k-1)));
    % % 0: outside assessed pressure coverage; 1: covered; 2: expected but missed.
    % coverageCode = double(quadPSPInfo.nodeAreaM2(:,k)>0)+2*double(quadPSPInfo.uncoveredNodes(:,k));
    % figure; Vis_DrawTriMesh(quadSurfaceMeshOnCartesianGrid_,0,coverageCode);
    % colormap([.70 .70 .70; .15 .55 .42; .85 .26 .15]); clim([-.5 2.5]);
    % cb = colorbar; cb.Ticks = [0 1 2];
    % cb.TickLabels = {'Outside assessed coverage','Covered','Missed'};
    % title(sprintf('3.4 PSP coverage, %d deg',4*(k-1)));
% end
% disp(table([0;4],pspTargetInfo.liftN/1000,quadPSPInfo.liftN/1000, ...
    % sum(quadPSPInfo.expectedNodes,1)',sum(quadPSPInfo.uncoveredNodes,1)', ...
    % 'VariableNames',{'AoA_deg','TriLift_kN','QuadLift_kN','ExpectedNodes','MissedNodes'}));

%%3.5 write aLoads_aa_0_original and aLoads_aa_4_original into loadingCond_
loadingCond_ = struct('arr', []);
boundaryNodeIDs = double(meshHierarchy_.nodesOnBoundary(:));
assert(isequal(size(aLoads_aa_0_Actual),[numel(boundaryNodeIDs),3]) && ...
       isequal(size(aLoads_aa_4_Actual),[numel(boundaryNodeIDs),3]), ...
       'WingCRM:LoadNodeOrder','The load rows must match the boundary node order.');
loadedRows = any(aLoads_aa_0_Actual~=0,2) | any(aLoads_aa_4_Actual~=0,2);
loadedNodeIDs = boundaryNodeIDs(loadedRows);
loadingCond_.arr = [loadedNodeIDs, double(aLoads_aa_0_Actual(loadedRows,:))];
loadingCond_(2).arr = [loadedNodeIDs, double(aLoads_aa_4_Actual(loadedRows,:))];
	
%%3.6 engine loads (later consideration)
engine.centerXY = [7.35 6.62];       % Attachment footprint center (m).
engine.halfWidthXY = [.40 .45];      % 0.80 x 0.90 m in the wing planform.
engine.massKg = 8761;               % GE90-115B dry mass.
engine.thrustN = 75e3;              % Assumed per-engine cruise thrust.
engine.thrustDir = [-1 0 0];        % Body-frame engine axis.
engine.cgOffset = [0 0 0];          % Relative to attachment center (m).
engine.thrustOffset = [0 0 0];      % Relative to attachment center (m).
[loadingCond_(3).arr,engineLoadInfo] = AssembleEngineLoad_WingCRM( ...
    quadSurfaceMeshOnCartesianGrid_,meshHierarchy_.nodesOnBoundary,engine);


%%3.7 Setup Fixations
xStart = 0.80; xEnd = 8.85; 
xStart = 0.88; xEnd = 9.15; %%Raw
fixingCond_ = ApplyFixation(xStart, xEnd);


%%3.8 Setup Passive elements
passiveElements_ = SetPassiveElements(loadingCond_(2).arr);

% Lower-wing PSP gap next to the root. Window is in physical metres.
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

%% Check FEM model
figure; ShowFEModel();


%%4.0 Port *.TopVoxel
testLoad = loadingCond_(2);
[~, overlapednodes] = intersect(testLoad.arr(:,1), loadingCond_(3).arr(:,1));
testLoad.arr(overlapednodes,2:4) = testLoad.arr(overlapednodes,2:4) + loadingCond_(3).arr(:,2:4);
% ExportTopVoxels_WingCRM('./out/WingCRM_R3800_e8x8x8mm_aa4.TopVoxel', loadingCond_(2));