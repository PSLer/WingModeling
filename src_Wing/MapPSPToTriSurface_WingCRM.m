function [nodalLoads,info] = MapPSPToTriSurface_WingCRM(source,cp,target,qInf,anglesDeg,options)
% Integrate PSP traction on retained target triangles using source P1 Cp.
% Rows of nodalLoads follow target.vertices. No load is assigned to the
% artificial face groups or quadrature points without a measured Cp.
if nargin<6, options=struct(); end
if ~isfield(options,'MaxDistance'), options.MaxDistance=.04; end
if ~isfield(options,'Refinement'), options.Refinement=1; end
if ~isfield(options,'MomentOrigin'), options.MomentOrigin=[0 0 0]; end
if ~isfield(options,'LoadedGroups')
    options.LoadedGroups=["inboard_wing","main_wing","wing_tip_original","wing_tip_stitch"];
end
validateattributes(options.MaxDistance,{'numeric'},{'real','finite','positive','scalar'});
validateattributes(options.Refinement,{'numeric'},{'scalar','integer','>=',0,'<=',3});
validateattributes(qInf,{'numeric'},{'real','finite','scalar','positive'});
validateattributes(anglesDeg,{'numeric'},{'real','finite','numel',size(cp,2)});
validateattributes(options.MomentOrigin,{'numeric'},{'real','finite','size',[1 3]});
assert(size(cp,1)==size(source.vertices,1),'WingCRM:PSPSize','Cp rows must match source vertex rows.');

sv=double(source.vertices);
sf=double(source.faces(ismember(source.faceBlockID,[3 4 5]),:));
sa=sv(sf(:,1),:); su=sv(sf(:,2),:)-sa; sw=sv(sf(:,3),:)-sa;
sn=cross(su,sw,2);
area2=vecnorm(sn,2,2);
sn=sn./max(area2,realmin);
betaDirection=cross(sw,sn,2)./max(area2,realmin);
gammaDirection=cross(sn,su,2)./max(area2,realmin);
planeOffset=sum(sa.*sn,2);
betaOffset=sum(sa.*betaDirection,2);
gammaOffset=sum(sa.*gammaDirection,2);
lo=min(sa,min(sa+su,sa+sw));
hi=max(sa,max(sa+su,sa+sw));
ids=find(area2>0);
assert(~isempty(ids),'WingCRM:PSPSource','Source mesh has no usable wing triangles.');
binOrigin=min(lo(ids,:),[],1)-options.MaxDistance;
binSize=max(.12,3*options.MaxDistance);
first=floor((lo(ids,:)-options.MaxDistance-binOrigin)/binSize)+1;
last=floor((hi(ids,:)+options.MaxDistance-binOrigin)/binSize)+1;
binDims=max(last,[],1);
width=max(last-first,[],1);
binIDs={}; binTriangles={};
for ix=0:width(1)
    for iy=0:width(2)
        for iz=0:width(3)
            ijk=first+[ix iy iz];
            active=all(ijk<=last,2);
            if any(active)
                qbin=ijk(active,:);
                binIDs{end+1,1}=sub2ind(binDims,qbin(:,1),qbin(:,2),qbin(:,3)); %#ok<AGROW>
                binTriangles{end+1,1}=ids(active); %#ok<AGROW>
            end
        end
    end
end
[linear,sortOrder]=sort(vertcat(binIDs{:}));
triByBin=vertcat(binTriangles{:});
triByBin=triByBin(sortOrder);
[occupied,starts]=unique(linear);
ends=[starts(2:end);numel(linear)+1]-1;
clear binIDs binTriangles linear sortOrder

tv=double(target.vertices);
loaded=ismember(target.groupNames(target.faceGroupID),options.LoadedGroups);
tf=double(target.faces(loaded,:));
assert(~isempty(tf),'WingCRM:PSPTarget','No target aerodynamic face groups found.');
a=tv(tf(:,1),:); b=tv(tf(:,2),:); c=tv(tf(:,3),:);
areaVector=cross(b-a,c-a,2)/2;
area=vecnorm(areaVector,2,2);
assert(all(area>0 & isfinite(area)),'WingCRM:PSPTarget','A loaded target triangle is degenerate.');
normal=areaVector./area;
[rule,weight]=integrationRule(options.Refinement);
nCases=size(cp,2);
nodalLoads=zeros(size(tv,1),3,nCases);
force=zeros(nCases,3); moment=force;
geometryArea=0; measured=zeros(nCases,1);
faceCoverage=zeros(size(tf,1),nCases);
for j=1:size(rule,1)
    N=rule(j,:);
    q=N(1)*a+N(2)*b+N(3)*c;
    [nearest,bary]=findSources(q);
    hit=find(nearest>0);
    geometryArea=geometryArea+weight(j)*sum(area(hit));
    nodes=sf(nearest(hit),:);
    for k=1:nCases
        values=reshape(cp(nodes(:),k),size(nodes));
        valid=all(isfinite(values),2);
        rows=hit(valid);
        pressure=qInf*sum(values(valid,:).*bary(rows,:),2);
        df=-weight(j)*pressure.*areaVector(rows,:);
        force(k,:)=force(k,:)+sum(df,1);
        moment(k,:)=moment(k,:)+sum(cross(q(rows,:)-options.MomentOrigin,df,2),1);
        measured(k)=measured(k)+weight(j)*sum(area(rows));
        faceCoverage(rows,k)=faceCoverage(rows,k)+weight(j);
        for axis=1:3
            increments=df(:,axis).*N;
            dofs=tf(rows,:);
            nodalLoads(:,axis,k)=nodalLoads(:,axis,k)+ ...
                accumarray(dofs(:),increments(:),[size(tv,1),1]);
        end
    end
end
info.forceN=force;
info.momentNm=moment;
info.liftN=sum(force.*[-sind(anglesDeg(:)),zeros(nCases,1),cosd(anglesDeg(:))],2);
info.totalAreaM2=sum(area);
info.geometryUnmappedAreaM2=max(0,info.totalAreaM2-geometryArea);
info.pressureMissingAreaM2=max(0,geometryArea-measured);
info.measuredAreaM2=measured;
info.coverage=measured/info.totalAreaM2;
info.loadedFaceIDs=find(loaded);
info.faceCoverage=faceCoverage;
info.forceResidualN=zeros(nCases,3);
info.momentResidualNm=zeros(nCases,3);
for k=1:nCases
    info.forceResidualN(k,:)=sum(nodalLoads(:,:,k),1)-force(k,:);
    info.momentResidualNm(k,:)=sum(cross(tv-options.MomentOrigin,nodalLoads(:,:,k),2),1)-moment(k,:);
end

    function [nearest,bary]=findSources(points)
        nearest=zeros(size(points,1),1);
        bary=zeros(size(points,1),3);
        ijk=floor((points-binOrigin)/binSize)+1;
        inside=find(all(ijk>=1 & ijk<=binDims,2));
        ijk=ijk(inside,:);
        key=sub2ind(binDims,ijk(:,1),ijk(:,2),ijk(:,3));
        [present,bin]=ismember(key,occupied);
        inside=inside(present);
        bin=bin(present);
        % Keep pair arrays bounded even if a bin contains many triangles.
        for start=1:2048:numel(inside)
            rows=inside(start:min(start+2047,numel(inside)));
            localBin=bin(start:min(start+2047,numel(inside)));
            count=ends(localBin)-starts(localBin)+1;
            row=repelem((1:numel(rows))',count);
            offsets=cumsum(count)-count;
            packed=repelem(starts(localBin)-offsets,count)+(0:sum(count)-1).';
            tri=triByBin(packed);
            p=points(rows(row),:);
            align=sum(normal(rows(row),:).*sn(tri,:),2);
            distance=abs(sum(p.*sn(tri,:),2)-planeOffset(tri));
            beta=sum(p.*betaDirection(tri,:),2)-betaOffset(tri);
            gamma=sum(p.*gammaDirection(tri,:),2)-gammaOffset(tri);
            alpha=1-beta-gamma;
            valid=align>=.5 & distance<=options.MaxDistance & ...
                min(min(alpha,beta),gamma)>=-1e-10 & max(max(alpha,beta),gamma)<=1+1e-10;
            score=distance-1e-11*align;
            candidates=find(valid);
            [~,order]=sortrows([row(candidates),score(candidates)],[1 2]);
            candidates=candidates(order);
            [~,take]=unique(row(candidates),'first');
            candidates=candidates(take);
            targetRows=rows(row(candidates));
            nearest(targetRows)=tri(candidates);
            bary(targetRows,:)=[alpha(candidates),beta(candidates),gamma(candidates)];
        end
    end
end

function [rule,weights]=integrationRule(level)
% Midpoint subdivision in target barycentric coordinates, then degree-2 rule.
triangles={eye(3)};
for i=1:level
    children=cell(4*numel(triangles),1);
    for j=1:numel(triangles)
        t=triangles{j};
        a=t(1,:); b=t(2,:); c=t(3,:);
        ab=(a+b)/2; bc=(b+c)/2; ca=(c+a)/2;
        children(4*j-3:4*j)={[a;ab;ca];[ab;b;bc];[ca;bc;c];[ab;bc;ca]};
    end
    triangles=children;
end
base=[2/3 1/6 1/6;1/6 2/3 1/6;1/6 1/6 2/3];
rule=zeros(3*numel(triangles),3);
for j=1:numel(triangles)
    rule(3*j-2:3*j,:)=base*triangles{j};
end
weights=ones(size(rule,1),1)/size(rule,1);
end
