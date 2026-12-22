%% This script declares some global variables
%%Solid Mesh
global outPath_; outPath_ = './out/';
global inputSurfaceTriMesh_; inputSurfaceTriMesh_ = struct('vertices', [], 'faces', []);
global originalSurfaceTriMeshFrom_p3d_; originalSurfaceTriMeshFrom_p3d_ = struct('vertices', [], 'faces', []);
global pspWingMesh_; pspWingMesh_ = struct('vertices', [], 'faces', []);
global quadSurfaceMeshOnCartesianGrid_; quadSurfaceMeshOnCartesianGrid_ = struct('vertices', [], 'faces', []);
global quadSurfaceMeshOnCartesianGridMorphed_; quadSurfaceMeshOnCartesianGridMorphed_ = struct('vertices', [], 'faces', []); %%nodes projected onto inputSurfaceTriMesh_
global meshHierarchy_; meshHierarchy_ = Data_CartesianMeshStruct();
global boundingBox_; boundingBox_ = [];
global bBox_; bBox_ = [];
global frame_; frame_ = [];
% bBox_.vertices = [
% 	15.023020579    26.386739200	2.100000000
% 	0.000000000  	0.000000000		0.000000000
% 	26.788998012    26.386739200	2.100000000
% 	11.765977433	0.000000000		0.000000000
% 	15.023020579    26.386739200	3.952866730
% 	0.000000000  	0.000000000		1.852866730
% 	26.788998012    26.386739200	3.952866730
% 	11.765977433	0.000000000		1.852866730
% ];
% bBox_.eNodMat = [2 4 3 1 6 8 7 5];	
% frame_ = [bBox_.vertices(4,:)-bBox_.vertices(2,:) bBox_.vertices(1,:)-bBox_.vertices(2,:) bBox_.vertices(6,:)-bBox_.vertices(2,:)];

%% Mesh & design domain description
% global surfTriMeshStruct_; %% input triangular surface mesh for voxelizing
global voxelizedVolume_; voxelizedVolume_ = []; %% voxelized model
global nelx_; %% mesh resolution = nelx_ * nely_ * nelz_
global nely_;
global nelz_; 
global nodeCoords_;

%%GMGS parameters
%% minimum number of elements along a single dimension
global loadDiagnostics_; loadDiagnostics_ = [];
global loadingCond_; loadingCond_ = []; %% applied forces
global fixingCond_; fixingCond_ = []; %% fixed nodes
global passiveElements_; passiveElements_ = [];
global passiveVoidElements_; passiveVoidElements_ = [];

global volumeFractionDesign_; volumeFractionDesign_ = 0;
global voxelsOnBoundary_; voxelsOnBoundary_ = [];


%% node-pick operations (to facilitate applying for boundary condition)
global hdPickedNode_; hdPickedNode_ = [];
global hdSelectionBox_; hdSelectionBox_ = [];
global pickedNodeCache_; pickedNodeCache_ = [];



