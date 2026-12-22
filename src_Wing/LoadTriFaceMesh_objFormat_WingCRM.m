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
	
	global bBox_ frame_;
	[bBox_,frame_] = fitWingBox(vertices,faces);	
end


function [box,frame] = fitWingBox(vertices,faces)
	% CRM coordinates use X along the chord, Y along the span and Z up.
	% Sample interior span stations so neither the root nor the tip cap sets the slopes.
	rootY = 0; % Physical wing-root plane in CRM work coordinates.
	maxY = max(vertices(:,2));
	stations = rootY + (maxY-rootY)*[.05; .95];
	edgeStart = vertices(reshape(faces(:,[1 2 3]),[],1),:);
	edgeEnd = vertices(reshape(faces(:,[2 3 1]),[],1),:);
	midChordX = zeros(size(stations));
	midHeight = zeros(size(stations));
	for i = 1:numel(stations)
		y = stations(i);
		crossing = (edgeStart(:,2)<y) ~= (edgeEnd(:,2)<y);
		a = edgeStart(crossing,:);
		b = edgeEnd(crossing,:);
		t = (y-a(:,2))./(b(:,2)-a(:,2));
		section = a+t.*(b-a);
		midChordX(i) = (min(section(:,1))+max(section(:,1)))/2;
		midHeight(i) = (min(section(:,3))+max(section(:,3)))/2;
	end
	% Fit the span direction through the sectional bounding-box centers.
	sweep = diff(midChordX)/diff(stations);
	dihedral = diff(midHeight)/diff(stations);
	basis = [1 0 0; sweep 1 dihedral; 0 0 1];
	localVertices = (vertices-vertices(1,:))/basis;
	lower = min(localVertices,[],1);
	lower(2) = rootY-vertices(1,2);
	upper = max(localVertices,[],1);
	bits = [0 0 0; 1 0 0; 1 1 0; 0 1 0; 0 0 1; 1 0 1; 1 1 1; 0 1 1];
	corners = vertices(1,:) + (lower+bits.*(upper-lower))*basis;
	box.eNodMat = [2 4 3 1 6 8 7 5];
	box.vertices(box.eNodMat,:) = corners;
	frame = reshape((corners([2 4 5],:)-corners(1,:)).',1,9);
end
