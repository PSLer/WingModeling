function fixingCond = ApplyFixation(xStart, xEnd, varargin)
	global meshHierarchy_;
if 1
	resX = meshHierarchy_.resX;
	resY = meshHierarchy_.resY;
	resZ = meshHierarchy_.resZ;
	fixGroup = zeros((resX+1)*(resY+1)*(resZ+1),1,'int8');
	fixGroup(meshHierarchy_.nodMapBack(meshHierarchy_.nodesOnBoundary),1) = 1;
	fixGroup = reshape(fixGroup, resY+1,resX+1,resZ+1);
	
	v1 = round(xStart/meshHierarchy_.eleSize(1));
	v2 = round(xEnd/meshHierarchy_.eleSize(1));
	
	fixGroup(1:end-1,:,:) = 0;
	fixGroup(end,1:v1,:) = 0;
	fixGroup(end,v2:end,:) = 0;
	
	allFixedNodes = find(fixGroup);
	numFixedNodes = numel(allFixedNodes);
	allFixedNodes = meshHierarchy_.nodMapForward(allFixedNodes);
	
	fixGroupEle = zeros(resX*resY*resZ,1,'int8');
	fixGroupEle(meshHierarchy_.eleMapBack(meshHierarchy_.elementsOnBoundary),1) = 1;
	fixGroupEle = reshape(fixGroupEle, resY,resX,resZ);	
	
	fixGroupEle(1:end-1,:,:) = 0;
	fixGroupEle(end,1:v1-1,:) = 0;
	fixGroupEle(end,v2+1:end,:) = 0;
	for ii=1:resX
		iEleStripe = fixGroupEle(end,ii,:); iEleStripe = squeeze(iEleStripe);
		tmp = find(iEleStripe);
		if isempty(tmp), continue; end
		fixGroupEle(end,ii,1:tmp(end)-1) = 0;
	end
	potentialEles = find(fixGroupEle);
	eleMapForward = zeros(resY,resX,resZ,1);
	eleMapForward(meshHierarchy_.eleMapBack) = (1:numel(meshHierarchy_.eleMapBack))';	
	potentialEles = eleMapForward(potentialEles);
	allNodesNew = [meshHierarchy_.eNodMat(potentialEles,:) meshHierarchy_.eNodMat(potentialEles,:)+1]; 
	allNodesNew = unique(allNodesNew);
	[~, ia, ~] = intersect(allFixedNodes, allNodesNew);
	
	fixingCond = [double(allFixedNodes) [zeros(numFixedNodes,1) ones(numFixedNodes,1) zeros(numFixedNodes,1)]];
	fixingCond(ia,2:4) = ones(numel(ia),3);
else
	if 2==nargin
		t = 1;
	else
		t = varargin{1};
	end
	resX = meshHierarchy_.resX;
	resY = meshHierarchy_.resY;
	resZ = meshHierarchy_.resZ;
	fixGroup = zeros((resX+1)*(resY+1)*(resZ+1),1,'int8');
	fixGroup(meshHierarchy_.nodMapBack(meshHierarchy_.nodesOnBoundary),1) = 1;
	fixGroup = reshape(fixGroup, resY+1,resX+1,resZ+1);
	
	v1 = round(xStart/meshHierarchy_.eleSize(1));
	v2 = round(xEnd/meshHierarchy_.eleSize(1));
	
	fixGroup(1:end-1,:,:) = 0;
	fixGroup(end,1:v1,:) = 0;
	fixGroup(end,v2:end,:) = 0;
	
	allFixedNodes = find(fixGroup);
	numFixedNodes = numel(allFixedNodes);
	
	fixingCond = [double(allFixedNodes) ones(numFixedNodes,3)];

	for ii=v1:1:v2
		tmp = squeeze(fixGroup(end,ii,:));
		tmp2 = find(tmp);
		if isempty(tmp2), continue; end
		fixGroup(end,ii,:) = 0;
		fixGroup(end,ii,tmp2(end-t:end)) = 1;
	end
	semiFixedNodes = find(fixGroup);
	[~, ia] = setdiff(allFixedNodes,semiFixedNodes);
	fixingCond(ia,[2 4]) = 0;
	
	[~, sortedFixedNodesMap] = sort(fixingCond(:,1));
	fixingCond = fixingCond(sortedFixedNodesMap,:);
	fixingCond(:,1) = double(meshHierarchy_.nodMapForward(fixingCond(:,1)));
end
end