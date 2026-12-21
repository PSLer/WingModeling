function [morphedMesh, info] = ProjectVoxelQuads_WingCRM(quadMesh, triMesh, mesh, nodeCoords)
% Intersect the input triangles along both signs of the voxel hull normals.
p = double(quadMesh.vertices);
q = quadMesh.faces;
n = size(p,1);
normals = zeros(n,3);
maxDistance = 0;
for first = 1:100000:size(q,1)
    f = q(first:min(first+99999,end),:);
    e1 = p(f(:,2),:)-p(f(:,1),:);
    e2 = p(f(:,4),:)-p(f(:,1),:);
    faceNormals = cross(e1,e2,2);
    maxDistance = max([maxDistance; vecnorm(e1+e2,2,2); vecnorm(e1-e2,2,2)]);
    for axis = 1:3
        normals(:,axis) = normals(:,axis) + accumarray(f(:),repmat(faceNormals(:,axis),4,1),[n 1]);
    end
end
normalLength = vecnorm(normals,2,2);
normals = normals./max(normalLength,realmin);
clear q

v = double(triMesh.vertices);
t = triMesh.faces;
a = v(t(:,1),:);
b = v(t(:,2),:);
c = v(t(:,3),:);
lo = min(a,min(b,c));
hi = max(a,max(b,c));
center = (lo+hi)/2;
u = b-a;
w = c-a;
plane = cross(u,w,2);
area = vecnorm(plane,2,2);
plane = plane./max(area,realmin);
capacity = 2*size(t,1);
boxLo = zeros(capacity,3);
boxHi = zeros(capacity,3);
children = zeros(capacity,2);
leaf = cell(capacity,1);
nodeCount = 0;
root = build(find(area>0));

% Search at most two voxel face diagonals, without clipping valid hits.
distance = repmat(2*maxDistance,n,1);
offset = zeros(n,1);
targetTriangle = zeros(n,1,'uint32');
tol = 64*eps(max(1,max(abs(v(:)))));
for first = 1:100000:n
    rows = (first:min(first+99999,n))';
    intersectTree(root,rows(normalLength(rows)>0));
end
morphedMesh = quadMesh;
morphedMesh.vertices = p+offset.*normals;
info.targetTriangle = targetTriangle;
info.signedDistance = offset;
[info.elementIDs,info.jacobianRatio,info.scaledJacobian] = ...
    boundaryHexQuality(mesh,nodeCoords,morphedMesh.vertices,offset~=0);

    function id = build(ids)
        nodeCount = nodeCount+1;
        id = nodeCount;
        boxLo(id,:) = min(lo(ids,:),[],1);
        boxHi(id,:) = max(hi(ids,:),[],1);
        if numel(ids)<=12
            leaf{id} = ids;
            return
        end
        [~,axis] = max(boxHi(id,:)-boxLo(id,:));
        [~,order] = sort(center(ids,axis));
        half = floor(numel(ids)/2);
        left = build(ids(order(1:half)));
        right = build(ids(order(half+1:end)));
        children(id,:) = [left right];
    end

    function intersectTree(id,rows)
        origin = p(rows,:);
        direction = normals(rows,:);
        % Intersect the signed projection segment with the box slabs.
        near = -distance(rows)-tol;
        far = distance(rows)+tol;
        for axis = 1:3
            moving = abs(direction(:,axis))>eps;
            fixedOutside = ~moving & (origin(:,axis)<boxLo(id,axis)-tol | origin(:,axis)>boxHi(id,axis)+tol);
            s0 = (boxLo(id,axis)-tol-origin(moving,axis))./direction(moving,axis);
            s1 = (boxHi(id,axis)+tol-origin(moving,axis))./direction(moving,axis);
            near(moving) = max(near(moving),min(s0,s1));
            far(moving) = min(far(moving),max(s0,s1));
            near(fixedOutside) = Inf;
        end
        rows = rows(near<=far);
        if isempty(rows), return; end
        if children(id,1)~=0
            intersectTree(children(id,1),rows);
            intersectTree(children(id,2),rows);
            return
        end
        for j = leaf{id}(:)'
            denom = normals(rows,:)*plane(j,:)';
            valid = abs(denom)>1e-12;
            ids = rows(valid);
            s = ((a(j,:)-p(ids,:))*plane(j,:)')./denom(valid);
            closer = abs(s)<=distance(ids);
            ids = ids(closer);
            s = s(closer);
            if isempty(ids), continue; end
            delta = p(ids,:)+s.*normals(ids,:)-a(j,:);
            edgeU = repmat(u(j,:),numel(ids),1);
            edgeW = repmat(w(j,:),numel(ids),1);
            beta = (cross(delta,edgeW,2)*plane(j,:)')/area(j);
            gamma = (cross(edgeU,delta,2)*plane(j,:)')/area(j);
            hit = beta>=-1e-9 & gamma>=-1e-9 & beta+gamma<=1+1e-9;
            ids = ids(hit);
            offset(ids) = s(hit);
            distance(ids) = abs(s(hit));
            targetTriangle(ids) = j;
        end
    end
end

function [elementIDs,ratio,scaled] = boundaryHexQuality(mesh,xyz,projected,moved)
% Sample the eight corners, eight Gauss points and center of each affected hex.
boundary = mesh.nodesOnBoundary(moved);
lookup = sparse(double(boundary),ones(numel(boundary),1),find(moved),mesh.numNodes,1);
corners = [-1 -1 -1; 1 -1 -1; 1 1 -1; -1 1 -1; -1 -1 1; 1 -1 1; 1 1 1; -1 1 1];
samples = [corners; corners/sqrt(3); 0 0 0];
dN = zeros(8,3,size(samples,1));
for k = 1:size(samples,1)
    a = 1+corners.*samples(k,:);
    dN(:,:,k) = corners.*[a(:,2).*a(:,3),a(:,1).*a(:,3),a(:,1).*a(:,2)]/8;
end

elementIDs = mesh.elementsOnBoundary(:);
ratio = nan(size(elementIDs));
scaled = nan(size(elementIDs));
for first = 1:50000:numel(elementIDs)
    rows = first:min(first+49999,numel(elementIDs));
    half = mesh.eNodMat(elementIDs(rows),:);
    hex = zeros(numel(rows),8);
    hex(:,[4 3 8 7]) = half;
    hex(:,[1 2 5 6]) = half+1;
    surfaceIDs = reshape(full(lookup(hex(:))),size(hex));
    affected = any(surfaceIDs>0,2);
    hex = hex(affected,:);
    surfaceIDs = surfaceIDs(affected,:);
    if isempty(hex), continue; end
    points = reshape(double(xyz(hex(:),:)),size(hex,1),8,3);
    j0x = reshape(points(:,2,:)-points(:,1,:),[],3);
    j0y = reshape(points(:,4,:)-points(:,1,:),[],3);
    j0z = reshape(points(:,5,:)-points(:,1,:),[],3);
    det0 = dot(j0x,cross(j0y,j0z,2),2)/8;
    for axis = 1:3
        coord = points(:,:,axis);
        coord(surfaceIDs>0) = projected(surfaceIDs(surfaceIDs>0),axis);
        points(:,:,axis) = coord-coord(:,1);
    end
    points = permute(points,[3 2 1]);
    minRatio = inf(size(det0));
    minScaled = inf(size(det0));
    for k = 1:size(samples,1)
        j = pagemtimes(points,dN(:,:,k));
        j = permute(j,[3 1 2]);
        jx = j(:,:,1); jy = j(:,:,2); jz = j(:,:,3);
        detJ = dot(jx,cross(jy,jz,2),2);
        minRatio = min(minRatio,detJ./det0);
        scale = vecnorm(jx,2,2).*vecnorm(jy,2,2).*vecnorm(jz,2,2);
        minScaled = min(minScaled,sign(det0).*detJ./max(scale,realmin));
    end
    ratio(rows(affected)) = minRatio;
    scaled(rows(affected)) = minScaled;
end
affected = ~isnan(ratio);
elementIDs = elementIDs(affected);
ratio = ratio(affected);
scaled = scaled(affected);
end

