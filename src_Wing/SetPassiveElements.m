% function passiveElements = SetPassiveElements(iLoad)
	% global meshHierarchy_;
	% allElementsMap = false(meshHierarchy_.numElements,1);
	% allElementsMap(meshHierarchy_.elementsOnBoundary) = true;
	% nodeStruct = struct('arr', []);
	% nodeStruct = repmat(nodeStruct, meshHierarchy_.numNodes, 1);
	% for ii=1:meshHierarchy_.numElements
		% if 0 || allElementsMap(ii) %%switch 0 to 1 for non-boundary fixation situations, efficiency loss
			% iNodesHalf = meshHierarchy_.eNodMat(ii,:);		
			% for jj=1:4
				% nodeStruct(iNodesHalf(jj)).arr(1,end+1) = ii;
				% nodeStruct(iNodesHalf(jj)+1).arr(1,end+1) = ii;
			% end
		% end
	% end
	
	% allLoadedNodes = nodeStruct(iLoad(:,1));
	% passiveElements = unique([allLoadedNodes.arr]);	
	
	% passiveElements = sort(passiveElements);
% end

function passiveElements = SetPassiveElements(iLoad)
    global meshHierarchy_;

    isLoadedNode = false(meshHierarchy_.numNodes, 1);
    isLoadedNode(iLoad(:,1)) = true;

    boundaryElements = meshHierarchy_.elementsOnBoundary(:);
    isPassive = false(numel(boundaryElements), 1);

    blockSize = 5e5;
    for first = 1:blockSize:numel(boundaryElements)
        rows = first:min(first + blockSize - 1, numel(boundaryElements));
        elementIDs = boundaryElements(rows);

        hit = false(numel(elementIDs), 1);
        for jj = 1:4
            iNodesHalf = meshHierarchy_.eNodMat(elementIDs, jj);
            hit = hit | isLoadedNode(iNodesHalf) | isLoadedNode(iNodesHalf + 1);
        end
        isPassive(rows) = hit;
    end

    passiveElements = sort(boundaryElements(isPassive));
end