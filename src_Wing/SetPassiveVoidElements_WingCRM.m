function passiveVoidMask = SetPassiveVoidElements_WingCRM(voxelizedModel, box, fixationX, referenceOBJ)
% Reuse the reference slot walls in physical coordinates. Cut through the
% thickness only in occupied (y,x) columns. fixationX is from ApplyFixation.
[ny,nx,nz] = size(voxelizedModel);
[corner,edges] = WingCRM_BoxEdges(box);
dx = edges(1,1)/nx;
xSeed = ((1:nx)-.5)*dx;
span = ((1:ny)'-.5)/ny;
y = corner(2)+span*edges(2,2);
rowX = corner(1)+span*edges(2,1);
slotPlanform = false(ny,nx);

reference = readReference(referenceOBJ);
rootX = box.vertices(box.eNodMat(1),1);
rootY = box.vertices(box.eNodMat(1),2);
rootAnchors = rootX+fixationX;
sides = ["leading","trailing"];
for side = 1:2
    name = sides(side);
    [main,rootOpeningEnd] = wallBounds(reference,name+"_edge_slot_walls",[rootY;y]);
    tip = wallBounds(reference,name+"_tip_exit",y);
    cross1 = crossSlotLimit(reference,name+"_cross_slot_1",y,abs(edges(2,2))/ny,side);
    cross2 = crossSlotLimit(reference,name+"_cross_slot_2",y,abs(edges(2,2))/ny,side);

    % The inner slot walls at the root follow the two fixation limits.
    % Fade the translation over the first uninterrupted spanwise opening.
    inner = 3-side;
    shift = rootAnchors(side)-main(1,inner);
    main = main(2:end,:);
    fadeLength = rootOpeningEnd-rootY;
    weight = max(0,1-(y-rootY)/fadeLength);
    main = main+shift*weight;

    for row = 1:ny
        x = rowX(row)+xSeed;
        slotPlanform(row,:) = slotPlanform(row,:) | ...
            slotColumns(x,dx,main(row,:)) | slotColumns(x,dx,tip(row,:));
        if side==1
            limit = max(cross1(row),cross2(row));
            if isfinite(limit)
                limit = max(limit,main(row,2));
                slotPlanform(row,:) = slotPlanform(row,:) | x<=limit;
            end
        else
            limit = min(cross1(row),cross2(row));
            if isfinite(limit)
                limit = min(limit,main(row,1));
                slotPlanform(row,:) = slotPlanform(row,:) | x>=limit;
            end
        end
    end
end

passiveVoidMask = false(ny,nx,nz);
for k = 1:nz
    passiveVoidMask(:,:,k) = voxelizedModel(:,:,k) & slotPlanform;
end
end

function limit = crossSlotLimit(mesh,groupName,y,dy,side)
% These groups contain the two transverse walls at the ends of the opening.
faces = mesh.faces(mesh.groupNames(mesh.faceGroupID)==groupName,:);
vertices = mesh.vertices(unique(faces(:)),:);
yEnds = [min(vertices(:,2)),max(vertices(:,2))];
atInboardWall = abs(vertices(:,2)-yEnds(1))<1e-8;
atOutboardWall = abs(vertices(:,2)-yEnds(2))<1e-8;
rows = y>=yEnds(1) & y<=yEnds(2);
if ~any(rows) && yEnds(2)>min(y)-dy/2 && yEnds(1)<max(y)+dy/2
    % Preserve the transverse cut when it falls between two coarse rows.
    [~,row] = min(abs(y-mean(yEnds)));
    rows(row) = true;
end
if side==1
    limit = -inf(size(y));
    innerX = [max(vertices(atInboardWall,1)),max(vertices(atOutboardWall,1))];
else
    limit = inf(size(y));
    innerX = [min(vertices(atInboardWall,1)),min(vertices(atOutboardWall,1))];
end
sampleY = min(yEnds(2),max(yEnds(1),y(rows)));
limit(rows) = interp1(yEnds,innerX,sampleY);
end

function columns = slotColumns(x,dx,bounds)
columns = x>=bounds(1) & x<=bounds(2);
if ~any(columns) && bounds(1)<bounds(2)
    % Keep a one-column opening when a narrow slot lies between centers.
    [distance,column] = min(abs(x-mean(bounds)));
    columns(column) = distance <= dx/2+diff(bounds)/2;
end
end

function [bounds,rootOpeningEnd] = wallBounds(mesh,groupName,y)
% A positive X normal enters a gap, a negative X normal leaves it.
faces = mesh.faces(mesh.groupNames(mesh.faceGroupID)==groupName,:);
a = mesh.vertices(faces(:,1),:);
b = mesh.vertices(faces(:,2),:);
c = mesh.vertices(faces(:,3),:);
normals = cross(b-a,c-a,2);
% Ignore the spanwise ends and skin fragments at the rounded tip.
wall = abs(normals(:,1))>0.1*vecnorm(normals,2,2);
p = [a(wall,:); b(wall,:); c(wall,:)];
q = [b(wall,:); c(wall,:); a(wall,:)];
positive = repmat(normals(wall,1)>0,3,1);
if nargout>1
    ends = [a(wall,2),b(wall,2),c(wall,2)];
    spans = sortrows([min(ends,[],2),max(ends,[],2)]);
    rootOpeningEnd = spans(1,2);
    for j = 2:size(spans,1)
        if spans(j,1)>rootOpeningEnd+1e-8, break; end
        rootOpeningEnd = max(rootOpeningEnd,spans(j,2));
    end
end
bounds = [inf(numel(y),1),-inf(numel(y),1)];
for row = 1:numel(y)
    hit = (p(:,2)<=y(row)) ~= (q(:,2)<=y(row));
    left = p(hit,:);
    right = q(hit,:);
    x = left(:,1)+(y(row)-left(:,2)).*(right(:,1)-left(:,1))./(right(:,2)-left(:,2));
    enters = positive(hit);
    bounds(row,:) = [min([inf;x(enters)]),max([-inf;x(~enters)])];
end
end

function mesh = readReference(fileName)
% The OBJ reader also updates the working box. Keep the active model's box.
global bBox_ frame_;
activeBox = bBox_;
activeFrame = frame_;
cleanup = onCleanup(@() restoreBox(activeBox,activeFrame)); %#ok<NASGU>
mesh = LoadTriFaceMesh_objFormat_WingCRM(fileName);
end

function restoreBox(box,frame)
global bBox_ frame_;
bBox_ = box;
frame_ = frame;
end
