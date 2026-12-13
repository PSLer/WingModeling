function [morphedMesh, info] = MorpheQuadSurfaceMesh_WingCRM(inputSurfaceTriMesh, quadSurfaceMeshOnCartesianGrid, options)
% Project quad vertices along target triangle normals, preserving quad connectivity.
% options.QualityMode is 'surface' (default) or 'volume'.
% options.SurfaceMinRatio is the minimum signed corner-area ratio (default 1e-3).
% options.Volume = struct('nodeCoords',nodeCoords_,'meshHierarchy',meshHierarchy_)
% enables Jacobian checks on active hexes incident to the compact boundary IDs.
% options.MaxDistance uses the coordinate unit of the meshes. It can be scalar
% or one value per source node. options.TargetGroupID can restrict source nodes
% to a specific OBJ group (zero means any group).
if nargin<3, options=struct(); end
if ~isfield(options,'QualityMode'), options.QualityMode='surface'; end
mode = validatestring(options.QualityMode,{'surface','volume'});
if ~isfield(options,'SurfaceMinRatio'), options.SurfaceMinRatio=1e-3; end
validateattributes(options.SurfaceMinRatio,{'numeric'},{'real','finite','scalar','>',0,'<',1});
if strcmp(mode,'volume') && (~isfield(options,'Volume') || isempty(options.Volume))
    error('WingCRM:ProjectionVolume','Volume mode requires options.Volume.');
end
p = double(quadSurfaceMeshOnCartesianGrid.vertices);
f = double(quadSurfaceMeshOnCartesianGrid.faces);
v = double(inputSurfaceTriMesh.vertices);
t = double(inputSurfaceTriMesh.faces);
n = size(p,1);
assert(size(f,2)==4 && size(t,2)==3,'WingCRM:ProjectionMesh','Expected source quads and target triangles.');
assert(n>0 && ~isempty(f) && ~isempty(t) && all(isfinite(p(:))) && all(isfinite(v(:))), ...
    'WingCRM:ProjectionMesh','Source and target must be nonempty finite surface meshes.');
a = v(t(:,1),:);
u = v(t(:,2),:)-a;
w = v(t(:,3),:)-a;
planeNormal = cross(u,w,2);
area = vecnorm(planeNormal,2,2);
planeNormal = planeNormal./max(area,realmin);
valid = all(isfinite(planeNormal),2) & area>0;
assert(any(valid),'WingCRM:ProjectionTarget','The target has no nondegenerate triangles.');
lower = min(a,min(a+u,a+w));
upper = max(a,max(a+u,a+w));
center = (lower+upper)/2;
localEdges = [f(:,[1 2]);f(:,[2 3]);f(:,[3 4]);f(:,[4 1])];
edgeLength = vecnorm(p(localEdges(:,1),:)-p(localEdges(:,2),:),2,2);
range = 1.5*accumarray(localEdges(:),repmat(edgeLength,2,1),[n 1],@max,0);
clear localEdges edgeLength
if isfield(options,'MaxDistance')
    range = double(options.MaxDistance(:));
    if isscalar(range), range = repmat(range,n,1); end
end
assert(numel(range)==n && all(isfinite(range)) && all(range>=0), ...
    'WingCRM:ProjectionDistance','MaxDistance must be finite and nonnegative.');
group = zeros(n,1);
targetGroups = zeros(size(t,1),1);
if isfield(options,'TargetGroupID')
    group = double(options.TargetGroupID(:));
    targetGroups = double(inputSurfaceTriMesh.faceGroupID(:));
    assert(numel(group)==n && numel(targetGroups)==size(t,1) && ...
        all(group>=0 & group==fix(group)), 'WingCRM:ProjectionGroup','Invalid target group IDs.');
end

% Area-weighted node normals, using both triangles of each original quad.
oldNormal = cross(p(f(:,2),:)-p(f(:,1),:),p(f(:,3),:)-p(f(:,1),:),2) + ...
    cross(p(f(:,3),:)-p(f(:,1),:),p(f(:,4),:)-p(f(:,1),:),2);
sourceNormal = zeros(n,3);
for j=1:3
    sourceNormal(:,j) = accumarray(f(:),repmat(oldNormal(:,j),4,1),[n 1]);
end
sourceNormal = sourceNormal./max(vecnorm(sourceNormal,2,2),realmin);

bestDistance = range;
bestAlignment = -inf(n,1);
faceID = zeros(n,1);
weights = nan(n,3);
projected = p;
nodeCount = 0;
capacity = 2*nnz(valid);
boxLo = zeros(capacity,3);
boxHi = zeros(capacity,3);
children = zeros(capacity,2);
leaf = cell(capacity,1);
root = build(find(valid));
visit(root,(1:n)');

% Backtrack locally. A limited point stays on its original projection segment.
d = projected-p;
alpha = double(faceID~=0);
morphed = projected;
volumeEnabled = strcmp(mode,'volume');
if volumeEnabled
    volume = options.Volume;
    M = volume.meshHierarchy;
    xyz = volume.nodeCoords;
    compact = M.nodesOnBoundary(:);
    assert(numel(compact)==n && size(xyz,1)==M.numNodes && ...
        size(M.eNodMat,2)==4 && size(xyz,2)==3, ...
        'WingCRM:ProjectionVolume','Expected the CRM half-connectivity and its compact boundary-node ordering.');
    tolerance = 8*eps(single(max(1,max(abs(p(:))))));
    assert(max(abs(double(xyz(compact,:))-p),[],'all')<=tolerance, ...
        'WingCRM:ProjectionVolume','Boundary vertices do not match the volume node order.');
    nodeToSurface = sparse(compact,ones(n,1),(1:n)',M.numNodes,1);
    checkElements = M.elementsOnBoundary(:);
    derivatives = hexDerivatives();
end
for pass=0:64
    morphed = p+alpha.*d;
    [limited,minRatio] = violations();
    if ~any(limited), break; end
    if pass==64
        % Last resort retains the valid starting mesh.
        alpha(:)=0;
        morphed=p;
        [limited,minRatio]=violations();
        if any(limited)
            error('WingCRM:ProjectionInvalidInput','The original volume or boundary fails the quality check.');
        end
        break
    elseif pass>=48
        alpha(limited)=0;
    else
        alpha(limited)=.8*alpha(limited);
    end
end
morphedMesh = quadSurfaceMeshOnCartesianGrid;
morphedMesh.vertices = morphed;
info.faceID = faceID;
info.barycentric = weights;
info.projectedVertices = projected;
info.displacement = morphed-p;
info.alpha = alpha;
info.status = uint8(faceID~=0);
info.status(faceID~=0 & alpha<1)=2;
% Status: 0 no admissible normal hit, 1 exact, 2 quality-limited.
info.qualityMode = mode;
info.volumeChecked = volumeEnabled;
info.minSampledJacobianRatio = minRatio;

    function id = build(ids)
        nodeCount = nodeCount+1;
        id = nodeCount;
        boxLo(id,:) = min(lower(ids,:),[],1);
        boxHi(id,:) = max(upper(ids,:),[],1);
        if numel(ids)<=12
            leaf{id}=ids;
            return
        end
        [~,axis] = max(boxHi(id,:)-boxLo(id,:));
        [~,perm] = sort(center(ids,axis));
        ids = ids(perm);
        half = floor(numel(ids)/2);
        left = build(ids(1:half));
        right = build(ids(half+1:end));
        children(id,:) = [left right];
    end

    function visit(id, rows)
        q = p(rows,:);
        boxDistance = vecnorm(max(0,max(boxLo(id,:)-q,q-boxHi(id,:))),2,2);
        rows = rows(boxDistance<=bestDistance(rows)+1e-12);
        if isempty(rows), return; end
        if children(id,1)~=0
            visit(children(id,1),rows);
            visit(children(id,2),rows);
            return
        end
        for j = leaf{id}(:).'
            normal = planeNormal(j,:);
            align = sourceNormal(rows,:)*normal.';
            signed = (p(rows,:)-a(j,:))*normal.';
            distance = abs(signed);
            closer = distance<bestDistance(rows)-1e-12;
            tie = abs(distance-bestDistance(rows))<=1e-12 & align>bestAlignment(rows);
            use = (closer | tie) & align>0.05 & ...
                (group(rows)==0 | group(rows)==targetGroups(j));
            ids = rows(use);
            if isempty(ids), continue; end
            xyz = p(ids,:)-signed(use).*normal;
            s = xyz-a(j,:);
            % Oriented subareas avoid a poorly conditioned 2x2 Gram solve.
            beta = (cross(s,repmat(w(j,:),numel(ids),1),2)*normal.')/area(j);
            gamma = (cross(repmat(u(j,:),numel(ids),1),s,2)*normal.')/area(j);
            bary = [1-beta-gamma beta gamma];
            inFace = all(bary>=-1e-10 & bary<=1+1e-10,2);
            ids = ids(inFace);
            faceID(ids) = j;
            weights(ids,:) = bary(inFace,:);
            projected(ids,:) = xyz(inFace,:);
            bestDistance(ids) = abs((p(ids,:)-a(j,:))*normal.');
            bestAlignment(ids) = sourceNormal(ids,:)*normal.';
        end
    end

    function [badNodes,minRatio] = violations()
        badNodes = false(n,1);
        minRatio = NaN;
        for start=1:100000:size(f,1)
            rows = start:min(start+99999,size(f,1));
            faces = f(rows,:);
            % The bilinear quad's area vector dotted with the original
            % (constant) quad normal is affine in the reference coordinates.
            % Positive corner values bound it everywhere on a voxel quad.
            bad = false(size(faces,1),1);
            for corner=1:4
                following = mod(corner,4)+1;
                preceding = mod(corner-2,4)+1;
                at = faces(:,corner);
                nxt = faces(:,following);
                prv = faces(:,preceding);
                ref = cross(p(nxt,:)-p(at,:),p(prv,:)-p(at,:),2);
                new = cross(morphed(nxt,:)-morphed(at,:),morphed(prv,:)-morphed(at,:),2);
                ratio = sum(ref.*new,2)./sum(ref.^2,2);
                bad = bad | ~isfinite(ratio) | ratio<options.SurfaceMinRatio;
            end
            badNodes(faces(bad,:))=true;
        end
        if ~volumeEnabled, return; end
        minRatio = inf;
        for start=1:20000:numel(checkElements)
            rows = checkElements(start:min(start+19999,numel(checkElements)));
            half = M.eNodMat(rows,:);
            hex = zeros(numel(rows),8);
            hex(:,[4 3 8 7])=half;
            hex(:,[1 2 5 6])=half+1;
            boundary = reshape(full(nodeToSurface(hex(:))),size(hex));
            moved = boundary>0;
            mapped = boundary(moved);
            x0 = zeros(size(hex,1),8,3);
            x1 = x0;
            for k=1:3
                coord = reshape(double(xyz(hex(:),k)),size(hex));
                x0(:,:,k)=coord;
                coord(moved)=morphed(mapped,k);
                x1(:,:,k)=coord;
            end
            invalid = false(size(hex,1),1);
            for k=1:size(derivatives,3)
                det0 = determinant(x0,derivatives(:,:,k));
                det1 = determinant(x1,derivatives(:,:,k));
                if any(~isfinite(det0) | det0<=0)
                    error('WingCRM:ProjectionInvalidHex','The original hex connectivity has nonpositive sampled detJ.');
                end
                ratio = det1./det0;
                invalid = invalid | ~isfinite(ratio) | ratio<.15;
                minRatio = min(minRatio,min(ratio));
            end
            ids = boundary(invalid,:);
            badNodes(ids(ids>0))=true;
        end
    end
end

function D = hexDerivatives()
signs = [-1 -1 -1;1 -1 -1;1 1 -1;-1 1 -1;-1 -1 1;1 -1 1;1 1 1;-1 1 1];
samples = [signs;signs/sqrt(3);0 0 0];
D = zeros(8,3,size(samples,1));
for i=1:size(samples,1)
    factors = 1+signs.*samples(i,:);
    for j=1:3
        D(:,j,i)=signs(:,j).*prod(factors(:,[1:j-1 j+1:3]),2)/8;
    end
end
end

function value = determinant(x,D)
a = x(:,:,1)*D; b = x(:,:,2)*D; c = x(:,:,3)*D;
value = sum(a.*cross(b,c,2),2);
end


