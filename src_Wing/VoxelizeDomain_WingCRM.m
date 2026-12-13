function [voxelizedModel, boundaryMeshQuad] = VoxelizeDomain_WingCRM(resCtrl, resScaling, varargin)
	global nelx_ nely_ nelz_;
	global inputSurfaceTriMesh_ bBox_;
	
	[cornerPot, boxEdges] = WingCRM_BoxEdges(bBox_);
	boxLengths = vecnorm(boxEdges,2,2).';
	elementSize = boxLengths(2) / resCtrl;
	dimensionResolutions = max(1, round(boxLengths/elementSize .* resScaling(:).'));
	nelx_ = dimensionResolutions(1);
	nely_ = dimensionResolutions(2);
	nelz_ = dimensionResolutions(3);

	triSurfaceMesh = inputSurfaceTriMesh_;
	resolution3D = [nely_, nelx_, nelz_];
	morphedBoundingBox = bBox_;
	voxelizedModel = Voxelizer_Tailored_GPT(triSurfaceMesh, resolution3D, morphedBoundingBox, cornerPot);
	
	boundaryMeshQuad = GenerateCartesianMesh3D_WingCRM(voxelizedModel);	
end


function boundaryMeshQuad = GenerateCartesianMesh3D_WingCRM(voxelizedModel, varargin)
	global bBox_;
	global nelx_ nely_ nelz_ meshHierarchy_;
	global nodeCoords_  eleCentroidList_;
	global numNodsAroundEleVec_;


	%    z
	%    |__ x
	%   / 
	%  -y                            
	%            8--------------7      	
	%			/ |			   /|	
	%          5-------------6	|
	%          |  |          |  |
	%          |  |          |  |	
	%          |  |          |  |   
	%          |  4----------|--3  
	%     	   | /           | /
	%          1-------------2             
	%			Hexahedral element		
	%%1. adjust voxel resolution for building Mesh Hierarchy 
	adjustedNelx = nelx_;
	adjustedNely = nely_;
	adjustedNelz = nelz_;

	%%3. initialize the finest mesh
	if exist('Data_CartesianMeshStruct','file')
		meshHierarchy_ = Data_CartesianMeshStruct();
	else
		meshHierarchy_ = struct();
	end
	meshHierarchy_.resX = adjustedNelx; nx = meshHierarchy_.resX;
	meshHierarchy_.resY = adjustedNely; ny = meshHierarchy_.resY;
	meshHierarchy_.resZ = adjustedNelz; nz = meshHierarchy_.resZ;
	[cornerPot, boxEdges] = WingCRM_BoxEdges(bBox_);
	elementEdges = boxEdges ./ [nx; ny; nz];
	meshHierarchy_.eleSize = vecnorm(elementEdges,2,2).';
	if isstruct(meshHierarchy_) || isprop(meshHierarchy_,'eleEdgeVectors')
		meshHierarchy_.eleEdgeVectors = [elementEdges(1,:); -elementEdges(2,:); elementEdges(3,:)];
	end

	%%4. identify solid&void elements
	meshHierarchy_.eleMapBack = find(voxelizedModel);
	meshHierarchy_.numElements = numel(meshHierarchy_.eleMapBack);
	% meshHierarchy_.eleMapForward = zeros(nx*ny*nz,1);	
	% meshHierarchy_.eleMapForward(meshHierarchy_.eleMapBack) = (1:meshHierarchy_.numElements)';
	%%5. discretize
	nodenrs = reshape(1:(nx+1)*(ny+1)*(nz+1), 1+ny, 1+nx, 1+nz);
	eNodVec = reshape(nodenrs(1:end-1,1:end-1,1:end-1)+1, nx*ny*nz, 1);
	meshHierarchy_.eNodMat = repmat(eNodVec(meshHierarchy_.eleMapBack),1,4);
	clear eNodVec
	tmp = [0 ny+[1 0] -1 (ny+1)*(nx+1)+[0 ny+[1 0] -1]];
	tmpNew = tmp([4 3 8 7]);
	for ii=1:4
		meshHierarchy_.eNodMat(:,ii) = meshHierarchy_.eNodMat(:,ii) + repmat(tmpNew(ii), meshHierarchy_.numElements,1);
	end
	nodenrs = zeros(size(nodenrs(:)));
	for ii=1:4
		nodenrs(meshHierarchy_.eNodMat(:,ii),1) = 1;
		nodenrs(meshHierarchy_.eNodMat(:,ii)+1,1) = 1;
	end
	meshHierarchy_.nodMapBack = find(nodenrs>0);
	clear nodenrs
	%%meshHierarchy_.nodMapBack = unique([meshHierarchy_.eNodMat; meshHierarchy_.eNodMat+1]);
	meshHierarchy_.numNodes = numel(meshHierarchy_.nodMapBack);
	meshHierarchy_.numDOFs = meshHierarchy_.numNodes*3;
	meshHierarchy_.nodMapForward = zeros((nx+1)*(ny+1)*(nz+1),1);
	meshHierarchy_.nodMapForward(meshHierarchy_.nodMapBack) = (1:meshHierarchy_.numNodes)';
	for ii=1:4
		meshHierarchy_.eNodMat(:,ii) = meshHierarchy_.nodMapForward(meshHierarchy_.eNodMat(:,ii));
	end
	
	%%6. identify boundary info.
	numNodsAroundEleVec_ = zeros(meshHierarchy_.numNodes,1,'single');
	for ii=1:4
		iNodes = meshHierarchy_.eNodMat(:,ii);
		numNodsAroundEleVec_(iNodes,:) = numNodsAroundEleVec_(iNodes) + 1;
		numNodsAroundEleVec_(iNodes+1,:) = numNodsAroundEleVec_(iNodes+1) + 1;
	end		
	meshHierarchy_.nodesOnBoundary = find(numNodsAroundEleVec_<8);
	allNodes = zeros(meshHierarchy_.numNodes,1);
	allNodes(meshHierarchy_.nodesOnBoundary) = 1;	
	tmp = zeros(meshHierarchy_.numElements,1);
	for ii=1:4
		tmp = tmp + allNodes(meshHierarchy_.eNodMat(:,ii)) + allNodes(meshHierarchy_.eNodMat(:,ii)+1);
	end
	meshHierarchy_.elementsOnBoundary = find(tmp>0);
	blockIndex = Solving_MissionPartition(meshHierarchy_.numElements, 5.0e6);
	meshHierarchy_.boundaryEleFaces = zeros(0,4);
	boundaryFaceOwners = zeros(0,1);
	neighborOffset = [-ny*nx, ny*nx, 1, -1, -ny, ny];
	for ii=1:size(blockIndex,1)				
		rangeIndex = (blockIndex(ii,1):blockIndex(ii,2))';
		eNodMatHalfBatch = meshHierarchy_.eNodMat(rangeIndex,:);
		ieNodMat = zeros(size(eNodMatHalfBatch,1),8);
		ieNodMat(:,[4 3 8 7]) = eNodMatHalfBatch;
		ieNodMat(:,[1 2 5 6]) = eNodMatHalfBatch+1;
		patchIndices = ieNodMat(:, [4 3 2 1  5 6 7 8  1 2 6 5  8 7 3 4  5 8 4 1  2 3 7 6])';
		patchIndices = reshape(patchIndices(:), 4, 6*numel(rangeIndex));
		elementIDs = meshHierarchy_.eleMapBack(rangeIndex);
		[iy,ix,iz] = ind2sub([ny nx nz],elementIDs);
		insideBox = [iz>1, iz<nz, iy<ny, iy>1, ix>1, ix<nx];
		isExterior = ~insideBox;
		for jj=1:6
			rows = insideBox(:,jj);
			isExterior(rows,jj) = ~voxelizedModel(elementIDs(rows) + neighborOffset(jj));
		end
		iExterior = find(isExterior.');
		iBoundaryEleFaces = patchIndices(:,iExterior);
		boundaryFaceOwners(end+1:end+numel(iExterior),1) = rangeIndex(ceil(iExterior/6));
		meshHierarchy_.boundaryEleFaces(end+1:end+size(iBoundaryEleFaces,2),:) = iBoundaryEleFaces';
	end		

	allNodes = zeros(meshHierarchy_.numNodes,1);
	allNodes(meshHierarchy_.nodesOnBoundary) = (1:numel(meshHierarchy_.nodesOnBoundary))';	
	meshHierarchy_.boundaryEleFaces = allNodes(meshHierarchy_.boundaryEleFaces);

	%%7. Recover coordinates from the one-dimensional grid seeds.
	xSeed = cornerPot(1) + (0:nx)*elementEdges(1,1);
	ySeed = cornerPot(2) + (0:ny)*elementEdges(2,2);
	zSeed = cornerPot(3) + (0:nz)*elementEdges(3,3);
	xShift = (0:ny)*elementEdges(2,1);
	zShift = (0:ny)*elementEdges(2,3);

	nodeIDs = meshHierarchy_.nodMapBack(meshHierarchy_.nodesOnBoundary);
	[iy,ix,iz] = ind2sub([ny+1 nx+1 nz+1],nodeIDs);
	meshHierarchy_.boundaryNodeCoords = zeros(numel(nodeIDs),3,'single');
	meshHierarchy_.boundaryNodeCoords(:,1) = reshape(xSeed(ix)+xShift(iy),[],1);
	meshHierarchy_.boundaryNodeCoords(:,2) = reshape(ySeed(iy),[],1);
	meshHierarchy_.boundaryNodeCoords(:,3) = reshape(zSeed(iz)+zShift(iy),[],1);
	
	boundaryMeshQuad.vertices = meshHierarchy_.boundaryNodeCoords;
	boundaryMeshQuad.faces = meshHierarchy_.boundaryEleFaces;
	boundaryMeshQuad.ownerElementIDs = boundaryFaceOwners;

	% Optional full active coordinates, using the same seeds and numbering:
	[iy,ix,iz] = ind2sub([ny+1 nx+1 nz+1],meshHierarchy_.nodMapBack);
	nodeCoords_ = single([reshape(xSeed(ix)+xShift(iy),[],1), ...
	    reshape(ySeed(iy),[],1), reshape(zSeed(iz)+zShift(iy),[],1)]);
	% [iy,ix,iz] = ind2sub([ny nx nz],meshHierarchy_.eleMapBack);
	% eleCentroidList_ = single(cornerPot + ([ix iy iz]-.5)*elementEdges);
end


function blockIndex = Solving_MissionPartition(totalSize, blockSize)
	numBlocks = ceil(totalSize/blockSize);		
	blockIndex = ones(numBlocks,2);
	blockIndex(1:numBlocks-1,2) = (1:1:numBlocks-1)' * blockSize;
	blockIndex(2:numBlocks,1) = blockIndex(2:numBlocks,1) + blockIndex(1:numBlocks-1,2);
	blockIndex(numBlocks,2) = totalSize;	
end