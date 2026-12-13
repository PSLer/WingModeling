function voxelizedModel = Voxelizer_Tailored_GPT(triSurfaceMesh, resolution3D, morphedBoundingBox, cornerPot)
	%VOXELIZER_TAILORED_GPT Center-sample a closed triangle mesh in an affine box.
	% eNodMat uses [000 100 110 010 001 101 111 011] in local [x y z].
	% cornerPot selects the starting corner. The three incident edges point inward.
	% Output is logical(nely,nelx,nelz), with y varying fastest.
	
	validateattributes(resolution3D, {'numeric'}, ...
		{'real','finite','positive','integer','numel',3}, mfilename, 'resolution3D');
	validateattributes(morphedBoundingBox.vertices, {'numeric'}, ...
		{'real','finite','size',[8 3]}, mfilename, 'morphedBoundingBox.vertices');
	validateattributes(morphedBoundingBox.eNodMat, {'numeric'}, ...
		{'real','finite','integer','>=',1,'<=',8,'numel',8});
	validateattributes(cornerPot, {'numeric'}, {'real','finite','numel',3});
	validateattributes(triSurfaceMesh.vertices, {'numeric'}, {'real','finite','ncols',3,'nonempty'});
	validateattributes(triSurfaceMesh.faces, {'numeric'}, ...
		{'real','finite','integer','positive','ncols',3,'nonempty','<=',size(triSurfaceMesh.vertices,1)});
	
	resolution3D = double(resolution3D(:).');
	nely = resolution3D(1);
	nelx = resolution3D(2);
	nelz = resolution3D(3);
	bboxVertices = double(morphedBoundingBox.vertices(morphedBoundingBox.eNodMat(:),:));
	cornerPot = double(cornerPot(:).');
	localBits = [0 0 0; 1 0 0; 1 1 0; 0 1 0; 0 0 1; 1 0 1; 1 1 1; 0 1 1];
	bboxTolerance = 1e-8 * max(1,max(max(bboxVertices,[],1)-min(bboxVertices,[],1)));
	distance = max(abs(bboxVertices-cornerPot),[],2);
	[closest,originID] = min(distance);
	if closest > bboxTolerance
		error('Voxelizer_Tailored_GPT:Corner','cornerPot must match a bounding-box vertex.');
	end
	origin = bboxVertices(originID,:);
	relativeBits = xor(localBits,localBits(originID,:));
	[~,edgeIDs] = ismember(eye(3),relativeBits,'rows');
	edgeVectors = bboxVertices(edgeIDs,:) - origin;
	if rcond(edgeVectors) < 1e-12
		error('Voxelizer_Tailored_GPT:Box','The bounding-box edges must be independent.');
	end
	boxError = bboxVertices - (origin + double(relativeBits)*edgeVectors);
	if any(abs(boxError(:)) > bboxTolerance)
		error('Voxelizer_Tailored_GPT:Box','The supplied corners do not form the expected parallelepiped.');
	end
	
	% Work in cell-index units: centers are (ix-.5,iy-.5,iz-.5).
	vertexCoords = ((double(triSurfaceMesh.vertices)-origin)/edgeVectors) .* [nelx nely nelz];
	eNodMat = double(triSurfaceMesh.faces);
	a = vertexCoords(eNodMat(:,1),:);
	b = vertexCoords(eNodMat(:,2),:);
	c = vertexCoords(eNodMat(:,3),:);
	clear vertexCoords eNodMat
	ab = b-a;
	ac = c-a;
	projectedArea = ab(:,1).*ac(:,2)-ab(:,2).*ac(:,1);
	% Edge-on faces have no crossings for this half-open projected rasterization.
	valid = projectedArea ~= 0;
	a = a(valid,:); b = b(valid,:); c = c(valid,:);
	area = projectedArea(valid);
	reverse = area < 0;
	tmp = b(reverse,:); b(reverse,:) = c(reverse,:); c(reverse,:) = tmp;
	area = abs(area);
	clear ab ac reverse tmp projectedArea valid
	
	% Assign a projected shared edge to exactly one of its two orientations.
	% This also lets coincident entry/exit hits at a silhouette cancel by parity.
	edgeAB = b(:,1:2)-a(:,1:2);
	edgeBC = c(:,1:2)-b(:,1:2);
	edgeCA = a(:,1:2)-c(:,1:2);
	ownsAB = edgeAB(:,2)>0 | (edgeAB(:,2)==0 & edgeAB(:,1)<0);
	ownsBC = edgeBC(:,2)>0 | (edgeBC(:,2)==0 & edgeBC(:,1)<0);
	ownsCA = edgeCA(:,2)>0 | (edgeCA(:,2)==0 & edgeCA(:,1)<0);
	xFirst = max(1,ceil(min([a(:,1),b(:,1),c(:,1)],[],2)+.5));
	xLast = min(nelx,floor(max([a(:,1),b(:,1),c(:,1)],[],2)+.5));
	yFirst = max(1,ceil(min([a(:,2),b(:,2),c(:,2)],[],2)+.5));
	yLast = min(nely,floor(max([a(:,2),b(:,2),c(:,2)],[],2)+.5));
	[first,order] = sort(xFirst);
	order = order(first<=xLast(order) & yFirst(order)<=yLast(order));
	first = xFirst(order);
	active = zeros(0,1);
	next = 1;
	voxelizedModel = false(nely,nelx,nelz);
	for ix = 1:nelx
		active = active(xLast(active)>=ix);
		firstNew = next;
		while next<=numel(first) && first(next)<=ix
			next = next+1;
		end
		active = [active; order(firstNew:next-1)]; %#ok<AGROW>
		if isempty(active)
			continue
		end
	
		% Bound candidate rasterization memory even for very elongated triangles.
		% The sparse event matrix covers one x slab, not the full bounding box.
		crossings = sparse(nely,nelz+1);
		xc = ix-.5;
		rangeCount = yLast(active)-yFirst(active)+1;
		rangeEnd = cumsum(rangeCount);
		chunkBudget = 2^17;
		begin = 1;
		while begin<=numel(active)
			finish = find(rangeEnd <= rangeEnd(begin)-rangeCount(begin)+chunkBudget,1,'last');
			finish = max([begin,finish]);
			ids = active(begin:finish);
			iyCount = rangeCount(begin:finish);
			offset = cumsum(iyCount)-iyCount;
			tri = repelem(ids,iyCount);
			iy = repelem(yFirst(ids)-offset,iyCount)+(0:sum(iyCount)-1).';
			yc = iy-.5;
			eAB = edgeAB(tri,1).*(yc-a(tri,2))-edgeAB(tri,2).*(xc-a(tri,1));
			eBC = edgeBC(tri,1).*(yc-b(tri,2))-edgeBC(tri,2).*(xc-b(tri,1));
			eCA = edgeCA(tri,1).*(yc-c(tri,2))-edgeCA(tri,2).*(xc-c(tri,1));
			% Scale the zero test by the two products in each edge predicate.
			tolAB = 16*eps(abs(edgeAB(tri,1).*(yc-a(tri,2)))+abs(edgeAB(tri,2).*(xc-a(tri,1))));
			tolBC = 16*eps(abs(edgeBC(tri,1).*(yc-b(tri,2)))+abs(edgeBC(tri,2).*(xc-b(tri,1))));
			tolCA = 16*eps(abs(edgeCA(tri,1).*(yc-c(tri,2)))+abs(edgeCA(tri,2).*(xc-c(tri,1))));
			hit = (eAB>tolAB | (abs(eAB)<=tolAB & ownsAB(tri))) & ...
				(eBC>tolBC | (abs(eBC)<=tolBC & ownsBC(tri))) & ...
				(eCA>tolCA | (abs(eCA)<=tolCA & ownsCA(tri)));
			t = tri(hit);
			z = (eBC(hit).*a(t,3)+eCA(hit).*b(t,3)+eAB(hit).*c(t,3))./area(t);
			% A crossing at a center takes effect at that center.
			iz = min(nelz+1,max(1,ceil(z+.5)));
			crossings = crossings+sparse(iy(hit),iz,ones(numel(iz),1),nely,nelz+1);
			begin = finish+1;
		end
		if any(mod(full(sum(crossings,2)),2))
			error('Voxelizer_Tailored_GPT:OddCrossings', ...
				'Odd ray-intersection count in logical x slab %d. Check surface closure and degeneracies.',ix);
		end
		slab = logical(mod(cumsum(full(crossings(:,1:nelz)),2),2));
		voxelizedModel(:,ix,:) = reshape(slab,nely,1,nelz);
	end
end
