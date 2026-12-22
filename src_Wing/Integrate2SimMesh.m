function Integrate2SimMesh()
	global meshHierarchy_;
	global passiveElements_ passiveVoidElements_;
	global loadingCond_ fixingCond_;
	
	% if isempty(passiveVoidElements_), return; end
	resX = meshHierarchy_.resX;
	resY = meshHierarchy_.resY;
	resZ = meshHierarchy_.resZ;
	eleMapForward = zeros(resY,resX,resZ,1);
	eleMapForward(meshHierarchy_.eleMapBack) = (1:numel(meshHierarchy_.eleMapBack))';		
	
	passiveVoidElements_ = eleMapForward(passiveVoidElements_);
	
	overlapedEles = intersect(passiveVoidElements_, passiveElements_);
	passiveElements_ = setdiff(passiveElements_, overlapedEles);
	
	
	%%Loads && fixations
	nodesOnPassiveVoids = [meshHierarchy_.eNodMat(passiveVoidElements_,:), meshHierarchy_.eNodMat(passiveVoidElements_,:)+1];
	nodesOnPassiveVoids = unique(nodesOnPassiveVoids);
	
	for ii=1:numel(loadingCond_)
		iLoadedNodes = loadingCond_(ii).arr(:,1);
		[~, invalidLoadedNodesPos, ~] = intersect(iLoadedNodes, nodesOnPassiveVoids);
		loadingCond_(ii).arr(invalidLoadedNodesPos,:) = [];
	end
	
	iFixedNodes = fixingCond_(:,1);
	[~, invalidFixedNodesPos, ~] = intersect(iFixedNodes, nodesOnPassiveVoids);
	fixingCond_(invalidFixedNodesPos,:) = [];
end