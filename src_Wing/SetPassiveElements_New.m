function passiveElements = SetPassiveElements_New(varargin)
    global meshHierarchy_;

	resX = meshHierarchy_.resX;
	resY = meshHierarchy_.resY;
	resZ = meshHierarchy_.resZ;

	% yStart = 1;
	% if 1==nargin
		% yCoord = varargin{1};
		% yStart = resY-round(yCoord/meshHierarchy_.eleSize(2))+1;		
		% yStart = max(1,yStart);
	% end
	
	allBoundaryElesMap = zeros(resX*resY*resZ,1,'int8');
	allBoundaryElesMap(meshHierarchy_.eleMapBack(meshHierarchy_.elementsOnBoundary),1) = 1;
	allBoundaryElesMap = reshape(allBoundaryElesMap, resY,resX,resZ);	
	
	allElesMap = zeros(resX*resY*resZ,1,'int8');
	allElesMap(meshHierarchy_.eleMapBack,1) = 1;
	allElesMap = reshape(allElesMap, resY,resX,resZ);		
	
	slice_yStart = allElesMap(1,:,:); 
	slice_yStart = squeeze(slice_yStart);
	sliceBoundary_yStart = GetBoundaryEles2D(slice_yStart);
	sliceBoundary_yStart = reshape(sliceBoundary_yStart, 1, resX, resZ);
	allBoundaryElesMap(1,:,:) = sliceBoundary_yStart;
	
	slice_yEnd = allElesMap(end,:,:); 
	slice_yEnd = squeeze(slice_yEnd);
	sliceBoundary_yEnd = GetBoundaryEles2D(slice_yEnd);
	sliceBoundary_yEnd = reshape(sliceBoundary_yEnd, 1, resX, resZ);
	allBoundaryElesMap(end,:,:) = sliceBoundary_yEnd;	

	eleMapForward = zeros(resY,resX,resZ,1);
	eleMapForward(meshHierarchy_.eleMapBack) = (1:numel(meshHierarchy_.eleMapBack))';		
	passiveElements = eleMapForward(find(allBoundaryElesMap));
end



function bSlice = GetBoundaryEles2D(voxelizedModel)	
	%    __ x
	%   / 
	%  -y         
	%		4--------3
	%	    |		 |		
	%		|		 |
	%		1--------2
	%	rectangular element	
	%%1. initialize characteristic size
	[nely, nelx] = size(voxelizedModel);
	%%2. initialize mesh
	mesh2D = Data_CartesianMeshStruct();
	mesh2D.resX = nelx; nx = mesh2D.resX;
	mesh2D.resY = nely; ny = mesh2D.resY;

	%%3. identify solid&void elements
	mesh2D.eleMapBack = find(voxelizedModel);
	mesh2D.eleMapBack = int32(mesh2D.eleMapBack);
	mesh2D.numElements = length(mesh2D.eleMapBack);
	mesh2D.eleMapForward = zeros(nx*ny,1);	
	mesh2D.eleMapForward(mesh2D.eleMapBack) = (1:mesh2D.numElements)';
	mesh2D.eleMapForward = int32(mesh2D.eleMapForward);
	%%4. discretize
	nodenrs = reshape(1:(nx+1)*(ny+1), 1+ny, 1+nx); nodenrs = int32(nodenrs);
	eNodVec = reshape(nodenrs(1:end-1,1:end-1)+1, nx*ny, 1);
	eNodMat = repmat(eNodVec(mesh2D.eleMapBack),1,4);
	tmp = [0 ny+[1 0] -1]; tmp = int32(tmp);
	for ii=1:4
		eNodMat(:,ii) = eNodMat(:,ii) + repmat(tmp(ii), mesh2D.numElements,1);
	end
	mesh2D.nodMapBack = unique(eNodMat);
	mesh2D.numNodes = length(mesh2D.nodMapBack);
	mesh2D.numDOFs = mesh2D.numNodes*2;
	mesh2D.nodMapForward = zeros((nx+1)*(ny+1),1);
	mesh2D.nodMapForward(mesh2D.nodMapBack) = ...
		(1:mesh2D.numNodes)';
	mesh2D.nodMapForward = int32(mesh2D.nodMapForward);
	for ii=1:4
		eNodMat(:,ii) = mesh2D.nodMapForward(eNodMat(:,ii));
	end
	
	%%5. identify boundary info.
	numNodsAroundEleVec = zeros(mesh2D.numNodes,1);
	for ii=1:4
		iNodes = eNodMat(:,ii);
		numNodsAroundEleVec(iNodes,:) = numNodsAroundEleVec(iNodes) + 1;
	end		
	mesh2D.nodesOnBoundary = int32(find(numNodsAroundEleVec<4));
	allNodes = zeros(mesh2D.numNodes,1,'int32');
	allNodes(mesh2D.nodesOnBoundary) = 1;	
	tmp = zeros(mesh2D.numElements,1,'int32');
	for ii=1:4
		tmp = tmp + allNodes(eNodMat(:,ii));
	end
	mesh2D.elementsOnBoundary = int32(find(tmp>0));					
	
	bSlice = zeros(nely*nelx,1,'int8');
	bSlice(mesh2D.eleMapBack(mesh2D.elementsOnBoundary)) = 1;
	bSlice = reshape(bSlice, nely, nelx);
end