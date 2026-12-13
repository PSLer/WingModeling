function meshInput = LoadTriFaceMesh_objFormat_WingCRM(fileName)
% Read a triangle OBJ without changing vertex or face order.
% groupNames(groupID(i)) is the OBJ group declaration for face i.
	lines = strip(regexprep(readlines(fileName), '#.*$', ''));
	isVertex = startsWith(lines,"v ") | startsWith(lines,"v"+char(9));
	isFace = startsWith(lines,"f ") | startsWith(lines,"f"+char(9));
	isGroup = lines=="g" | startsWith(lines,"g ") | startsWith(lines,"g"+char(9));
	numVertices = nnz(isVertex);
	numFaces = nnz(isFace);
	if numVertices==0 || numFaces==0
		error('WingCRM:OBJEmpty','OBJ must contain vertices and triangular faces.');
	end

	vertexRows = strip(extractAfter(lines(isVertex),1));
	vertices = sscanf(strjoin(vertexRows,newline),'%f',[3 Inf]).';
	% Fall back for OBJ files with per-vertex attributes beyond XYZ.
	if size(vertices,1)~=numVertices || any(count(vertexRows," ")~=2)
		vertices = zeros(numVertices,3);
		for ii=1:numVertices
			row = sscanf(vertexRows(ii),'%f');
			if numel(row)<3 || any(~isfinite(row(1:3)))
				error('WingCRM:OBJVertex','Invalid OBJ vertex at vertex row %d.',ii);
			end
			vertices(ii,:) = row(1:3).';
		end
	end
	if any(~isfinite(vertices(:)))
		error('WingCRM:OBJVertex','OBJ coordinates must be finite.');
	end

	faceRows = strip(extractAfter(lines(isFace),1));
	% OBJ face tokens can be v, v/vt, v//vn, or v/vt/vn.
	faceRows = regexprep(faceRows,'/[^\s]*','');
	valid = ~cellfun('isempty',regexp(cellstr(faceRows), ...
		'^[+-]?\d+\s+[+-]?\d+\s+[+-]?\d+$','once'));
	if ~all(valid)
		error('WingCRM:OBJFace','Expected exactly three OBJ vertex indices at face row %d.',find(~valid,1));
	end
	faces = sscanf(strjoin(faceRows,newline),'%f',[3 Inf]).';
	if any(faces(:)<0)
		verticesSeen = cumsum(isVertex);
		verticesSeen = verticesSeen(isFace);
		for jj=1:3
			negative = faces(:,jj)<0;
			faces(negative,jj) = verticesSeen(negative)+1+faces(negative,jj);
		end
	end
	if any(faces(:)<1 | faces(:)>numVertices) || ...
			any(faces(:,1)==faces(:,2) | faces(:,1)==faces(:,3) | faces(:,2)==faces(:,3))
		error('WingCRM:OBJIndex','Invalid or repeated OBJ vertex index.');
	end

	names = strip(extractAfter(lines(isGroup),1));
	names(strlength(names)==0) = "default";
	names = ["default";names];
	groupAtLine = cumsum(isGroup)+1;
	[meshInput.groupNames,~,meshInput.faceGroupID] = unique(names(groupAtLine(isFace)),'stable');
	meshInput.vertices = vertices;
	meshInput.faces = faces;
	meshInput = orderfields(meshInput,{'vertices','faces','groupNames','faceGroupID'});
end
