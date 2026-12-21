function [engineLoad,info] = AssembleEngineLoad_WingCRM(quadMesh,boundaryNodeIDs,engine)
% Apply a force and moment over a fixed XY footprint on the lower wing skin.
% Offsets are measured in metres from the area-weighted attachment center.
v=quadMesh.vertices;
f=quadMesh.faces;
boundaryNodeIDs=boundaryNodeIDs(:);
assert(size(f,2)==4 && numel(boundaryNodeIDs)==size(v,1), ...
    'WingCRM:EngineNodeOrder','Boundary IDs must match the quadrilateral vertex order.');
validateattributes(engine.centerXY,{'numeric'},{'real','finite','size',[1 2]});
validateattributes(engine.halfWidthXY,{'numeric'},{'real','finite','positive','size',[1 2]});
validateattributes(engine.massKg,{'numeric'},{'real','finite','nonnegative','scalar'});
validateattributes(engine.thrustN,{'numeric'},{'real','finite','nonnegative','scalar'});
validateattributes(engine.thrustDir,{'numeric'},{'real','finite','size',[1 3]});
assert(norm(engine.thrustDir)>0,'WingCRM:EngineDirection','Thrust direction must be nonzero.');
validateattributes(engine.cgOffset,{'numeric'},{'real','finite','size',[1 3]});
validateattributes(engine.thrustOffset,{'numeric'},{'real','finite','size',[1 3]});
lo=engine.centerXY-engine.halfWidthXY;
hi=engine.centerXY+engine.halfWidthXY;

% Filter in chunks. Only the small attachment patch needs clipping.
nodeArea=sparse(size(v,1),1);
for first=1:100000:size(f,1)
    rows=first:min(first+99999,size(f,1));
    faces=f(rows,:);
    xy1=v(faces(:,1),1:2); xy2=v(faces(:,2),1:2);
    xy3=v(faces(:,3),1:2); xy4=v(faces(:,4),1:2);
    overlaps=all(max(max(xy1,xy2),max(xy3,xy4))>lo & ...
                 min(min(xy1,xy2),min(xy3,xy4))<hi,2);
    faces=faces(overlaps,:);
    p=double(v(faces(:,1),:));
    e1=double(v(faces(:,2),:))-p;
    e2=double(v(faces(:,4),:))-p;
    n=cross(e1,e2,2);
    lower=find(n(:,3)<-.5*vecnorm(n,2,2));
    localArea=zeros(numel(lower),4);
    for j=1:numel(lower)
        k=lower(j);
        polygon=double(v(faces(k,:),1:2));
        for axis=1:2
            polygon=clipEdge(polygon,axis,lo(axis),1);
            polygon=clipEdge(polygon,axis,hi(axis),-1);
        end
        if size(polygon,1)<3, continue; end
        basis=[e1(k,1:2);e2(k,1:2)];
        uv=(polygon-p(k,1:2))/basis;
        scale=norm(n(k,:))/abs(det(basis));
        for t=2:size(polygon,1)-1
            r=polygon(t,:)-polygon(1,:);
            s=polygon(t+1,:)-polygon(1,:);
            triangleArea=abs(r(1)*s(2)-r(2)*s(1))*scale/2;
            quadrature=[2 1 1;1 2 1;1 1 2]/6+eye(3)/3;
            local=quadrature*uv([1 t t+1],:);
            x=local(:,1); y=local(:,2);
            N=[(1-x).*(1-y),x.*(1-y),x.*y,(1-x).*y];
            localArea(j,:)=localArea(j,:)+triangleArea*sum(N,1)/3;
        end
    end
    nodeBlock=faces(lower,:);
    active=localArea(:)>0;
    ids=double(nodeBlock(:));
    nodeArea=nodeArea+sparse(ids(active),ones(nnz(active),1),localArea(active),size(v,1),1);
end
[nodes,~,area]=find(nodeArea);
assert(~isempty(nodes),'WingCRM:EngineFootprint', ...
    'No lower-wing faces overlap the physical engine footprint. Check mesh and footprint coordinates.');
w=area/sum(area);
x=double(v(nodes,:));
center=w.'*x;
r=x-center;
gravity=[0 0 -9.80665*engine.massKg];
thrust=engine.thrustN*engine.thrustDir/norm(engine.thrustDir);
resultant=gravity+thrust;
requestedMoment=cross(engine.cgOffset,gravity)+cross(engine.thrustOffset,thrust);
force=w.*resultant;
if any(requestedMoment~=0)
    J=eye(3)*sum(w.*sum(r.^2,2))-r.'*(w.*r);
    assert(rcond(J)>1e-12,'WingCRM:EngineFootprint','The attachment patch cannot resolve the requested moment.');
    force=force+w.*cross(repmat((J\requestedMoment.').',numel(nodes),1),r,2);
end
engineLoad=[double(boundaryNodeIDs(nodes)),force];
info.attachmentCenterM=center;
info.attachmentAreaM2=sum(area);
info.nodeCount=numel(nodes);
info.forceN=sum(force,1);
info.momentAtAttachmentNm=sum(cross(r,force,2),1);
info.requestedMomentNm=requestedMoment;
info.momentAtRootOriginNm=sum(cross(x,force,2),1);
assert(norm(info.forceN-resultant)<=1e-10*max(1,norm(resultant)));
assert(norm(info.momentAtAttachmentNm-requestedMoment)<=1e-8*max(1,norm(resultant)+norm(requestedMoment)));
end

function out=clipEdge(p,axis,value,sense)
out=zeros(0,2);
if isempty(p), return; end
previous=p(end,:);
dp=sense*(previous(axis)-value);
for j=1:size(p,1)
    current=p(j,:);
    dc=sense*(current(axis)-value);
    if (dp>=0)~=(dc>=0)
        out(end+1,:)=previous+(dp/(dp-dc))*(current-previous); %#ok<AGROW>
    end
    if dc>=0, out(end+1,:)=current; end %#ok<AGROW>
    previous=current;
    dp=dc;
end
end
