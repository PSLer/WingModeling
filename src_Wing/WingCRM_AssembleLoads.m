function [loadingCond,diagnostics] = WingCRM_AssembleLoads(voxelMap,dataDir,qInf,engine)
% Compact IDs; dimensions [loaded nodes, ID/Fx/Fy/Fz, load case].
global inputSurfaceTriMesh_ bBox_ meshHierarchy_;
validateattributes(qInf,{'numeric'},{'scalar','finite','positive'});
M = meshHierarchy_;
v = double(inputSurfaceTriMesh_.vertices);
f = double(inputSurfaceTriMesh_.faces);
mask = readmatrix(fullfile(dataDir,'CRM_WB_half_wing_000_aero_faces.dat'));
assert(numel(mask)==size(f,1) && all(mask==0 | mask==1), ...
    'WingCRM:FaceMask','The aerodynamic mask must match the supplied PLY face order.');
f = f(mask==1,:);
a = v(f(:,1),:); b = v(f(:,2),:); c = v(f(:,3),:);
areaVector = cross(b-a,c-a,2)/2;
[activeNodes,~,local] = unique(f(:));
local = reshape(local,size(f));
normal = zeros(numel(activeNodes),3);
for axis = 1:3
    normal(:,axis) = accumarray(local(:),repmat(areaVector(:,axis),3,1),[numel(activeNodes),1]);
end
x = v(activeNodes,:);
[cp,diagnostics] = readPressure(dataDir,x,normal(:,3)>=0);
% Exact P1 consistent load for a linearly interpolated Cp on each triangle.
forces = zeros(numel(activeNodes),3,2);
for k = 1:2
    faceCp = reshape(cp(local(:),k),size(local));
    meanTerm = sum(faceCp,2);
    for j = 1:3
        t = -qInf*(meanTerm+faceCp(:,j))/12;
        for axis = 1:3
            forces(:,axis,k) = forces(:,axis,k)+ ...
                accumarray(local(:,j),t.*areaVector(:,axis),[numel(activeNodes),1]);
        end
    end
end
[nodes,weights] = faceTransfer(voxelMap,bBox_,M.nodMapForward,x,normal);
sourceRows = repmat((1:size(nodes,1))',4,1);
[ids,~,compressed] = unique(nodes(:));
T = sparse(sourceRows,compressed,weights(:),size(nodes,1),numel(ids));
targetForces = reshape(T.'*reshape(forces,[],6),numel(ids),3,2);
[corner,edges] = boxGeometry(bBox_);
[ny,nx,nz] = size(voxelMap);
[iy,ix,iz] = ind2sub([ny+1 nx+1 nz+1],M.nodMapBack(ids));
coordinates = corner+([ix iy iz]-1)*(edges./[nx;ny;nz]);
root = [0 0 0];
for k = 1:2
    diagnostics.aeroForceSurface(k,:) = sum(forces(:,:,k),1);
    diagnostics.aeroForceVoxel(k,:) = sum(targetForces(:,:,k),1);
    diagnostics.aeroMomentSurface(k,:) = sum(cross(x-root,forces(:,:,k),2),1);
    diagnostics.aeroMomentVoxel(k,:) = sum(cross(coordinates-root,targetForces(:,:,k),2),1);
end
diagnostics.momentReference = root;
diagnostics.anglesDeg = [0 4];
diagnostics.qInfPa = qInf;
engineIDs = unique(engine.nodeIDs(:));
assert(all(engineIDs>=1 & engineIDs<=M.numNodes & engineIDs==fix(engineIDs)));
if any([engine.weightN,engine.thrustN]~=0)
    assert(~isempty(engineIDs),'WingCRM:EngineAttachment','Provide compact attachment node IDs for the engine load.');
end
assert(isscalar(engine.weightN) && engine.weightN>=0 && numel(engine.thrustN)==2 && ...
    all(engine.thrustN>=0) && isequal(size(engine.thrustDir),[2 3]) && ...
    all(isfinite([engine.weightN,engine.thrustN(:).',engine.thrustDir(:).'])) && ...
    all(vecnorm(engine.thrustDir,2,2)>0),'WingCRM:EngineInput','Invalid engine load settings.');
allIDs = unique([ids;engineIDs]);
[~,a] = ismember(ids,allIDs);
[~,e] = ismember(engineIDs,allIDs);
loadingCond = zeros(numel(allIDs),4,2);
for k = 1:2
    loadingCond(:,1,k) = allIDs;
    loadingCond(a,2:4,k) = targetForces(:,:,k);
    if ~isempty(e)
        direction = engine.thrustDir(k,:)/norm(engine.thrustDir(k,:));
        F = engine.thrustN(k)*direction+[0 0 -engine.weightN];
        loadingCond(e,2:4,k) = loadingCond(e,2:4,k)+F/numel(e);
    end
end
end

function [cp,diagnostics] = readPressure(dataDir,x,upper)
grid = readNumbers(fullfile(dataDir,'CRM_WB.formatted.p3d'));
n = grid(1); header = 1+3*n;
dims = reshape(grid(2:header),3,[]).';
assert(n==5 && all(dims(:,3)==1),'WingCRM:PSPGrid','Expected the NASA WB five-block surface grid.');
cases = {readNumbers(fullfile(dataDir,'003501.c3d')),readNumbers(fullfile(dataDir,'003509.c3d'))};
for k=1:2
    assert(isequal(cases{k}(1:header),grid(1:header)));
end
% Translation used for CRM_WB_half_wing_000.ply, in the NASA inch frame.
origin = [993.3617642252567,121,120.05564589];
pts = cell(2,1); vals = cell(2,1);
pos = header;
sol = header;
for block = 1:n
    ni = dims(block,1); nj = dims(block,2); count = ni*nj;
    xyz = (reshape(grid(pos+(1:3*count)),count,3)-origin)*.0254;
    values = [cases{1}(sol+4+(1:count)),cases{2}(sol+4+(1:count))];
    pos = pos+3*count; sol = sol+4+5*count;
    if block<3
        continue
    end
    ind = reshape(1:count,ni,nj);
    a=ind(1:end-1,1:end-1); b=ind(2:end,1:end-1);
    c=ind(2:end,2:end); d=ind(1:end-1,2:end);
    tri=[a(:),b(:),c(:);a(:),c(:),d(:)];
    vec = cross(xyz(tri(:,2),:)-xyz(tri(:,1),:),xyz(tri(:,3),:)-xyz(tri(:,1),:),2);
    for side=1:2
        idx = unique(tri((vec(:,3)>0)==(side==1),:));
        pts{side} = [pts{side};xyz(idx,1:2)]; %#ok<AGROW>
        vals{side} = [vals{side};values(idx,:)]; %#ok<AGROW>
    end
end
assert(pos==numel(grid) && all(cellfun(@numel,cases)==sol));
cp = zeros(size(x,1),2);
for side=1:2
    select = upper==(side==1);
    for k=1:2
        ok = isfinite(vals{side}(:,k)) & vals{side}(:,k)~=9.999;
        [uv,~,group] = unique(pts{side}(ok,:),'rows');
        values = accumarray(group,vals{side}(ok,k),[],@mean);
        interpolant = scatteredInterpolant(uv,values,'linear','none');
        mapped = interpolant(x(select,1:2));
        out = ~isfinite(mapped);
        if any(out)
            interpolant.Method = 'nearest'; interpolant.ExtrapolationMethod = 'nearest';
            ids = find(select);
            mapped(out) = interpolant(x(ids(out),1:2));
        end
        cp(select,k) = mapped;
        diagnostics.missingPSPNodes(side,k) = nnz(~ok);
        diagnostics.nearestExtrapolatedTargetNodes(side,k) = nnz(out);
    end
end
assert(all(isfinite(cp(:))));
end

function values = readNumbers(path)
fid = fopen(path,'r');
assert(fid>=0,'WingCRM:PSPFile','Cannot open %s.',path);
cleanup = onCleanup(@()fclose(fid)); %#ok<NASGU>
values = fscanf(fid,'%f');
end

function [corner,edges] = boxGeometry(bBox)
c = bBox.vertices(bBox.eNodMat,:);
corner = c(4,:);
edges = c([3 1 8],:)-corner;
end

function [nodes,weights] = faceTransfer(map,bBox,nodeMap,x,normal)
% u_s=T*u_b. Scatter consistent source nodal loads with T transpose.
[ny,nx,nz] = size(map);
[corner,edges] = boxGeometry(bBox);
steps = edges./[nx;ny;nz];
q = (x-corner)/steps;
dims = [nx ny nz];
base = min(dims,max(1,floor(q)+1));
nn = size(x,1);
nodes = zeros(nn,4);
weights = zeros(nn,4);
best = inf(nn,1);
outward = inv(steps).';
outward = outward./vecnorm(outward,2,2);
normal = normal./max(realmin,vecnorm(normal,2,2));
nShape = [ny+1 nx+1 nz+1];
for radius=1:4
    if radius==1
        pending = (1:nn)';
    else
        pending = find(~isfinite(best));
    end
    if isempty(pending), break; end
    for dx=-radius:radius
        for dy=-radius:radius
            for dz=-radius:radius
                if radius>1 && max(abs([dx dy dz]))~=radius, continue; end
                cellXYZ = base(pending,:)+[dx dy dz];
                valid = all(cellXYZ>=1 & cellXYZ<=dims,2);
                ids = pending(valid);
                cellXYZ = cellXYZ(valid,:);
                solid = map(sub2ind([ny nx nz],cellXYZ(:,2),cellXYZ(:,1),cellXYZ(:,3)));
                ids = ids(solid);
                cellXYZ = cellXYZ(solid,:);
                for axis=1:3
                    tangents = setdiff(1:3,axis,'stable');
                    for side=0:1
                        neighbor = cellXYZ;
                        neighbor(:,axis) = neighbor(:,axis)+2*side-1;
                        within = neighbor(:,axis)>=1 & neighbor(:,axis)<=dims(axis);
                        exposed = ~within;
                        j = neighbor(within,:);
                        exposed(within) = ~map(sub2ind([ny nx nz],j(:,2),j(:,1),j(:,3)));
                        rows = ids(exposed);
                        faceBase = cellXYZ(exposed,:)-1;
                        faceBase(:,axis) = faceBase(:,axis)+side;
                        local = min(1,max(0,q(rows,tangents)-faceBase(:,tangents)));
                        at = faceBase;
                        at(:,tangents) = at(:,tangents)+local;
                        align = normal(rows,:)*outward(axis,:).'*(2*side-1);
                        score = sum(((q(rows,:)-at)*steps).^2,2) .* (1+.25*(1-align));
                        use = score<best(rows);
                        rows = rows(use); faceBase = faceBase(use,:); local = local(use,:);
                        best(rows) = score(use);
                        for k=1:4
                            offsets = [mod(k-1,2),floor((k-1)/2)];
                            n = faceBase+1;
                            n(:,tangents) = n(:,tangents)+offsets;
                            nodes(rows,k) = nodeMap(sub2ind(nShape,n(:,2),n(:,1),n(:,3)));
                            weights(rows,k) = prod(local.*offsets+(1-local).*(1-offsets),2);
                        end
                    end
                end
            end
        end
    end
end
assert(all(isfinite(best)) && all(nodes(:)>0),'WingCRM:LoadTransfer', ...
    'A loaded triangle node is too far from an active exterior voxel face. Check resolution and geometry.');
end
