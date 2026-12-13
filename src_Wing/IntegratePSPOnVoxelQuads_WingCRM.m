function [loads,info] = IntegratePSPOnVoxelQuads_WingCRM(source,cp,skin,quads,voxelMap,bBox,qInf,anglesDeg,options)
% Direct PSP traction integration on Q1 voxel faces using directional surface maps.
% The physical area is partitioned among three grid directions; each directional
% ray is owned by its closest exposed face of the same orientation.
if nargin<9, options=struct(); end
if ~isfield(options,'Order'), options.Order=2; end
if ~isfield(options,'BatchSize'), options.BatchSize=3000; end
if ~isfield(options,'MomentOrigin'), options.MomentOrigin=[0 0 0]; end
if ~isfield(options,'LoadedGroups')
    options.LoadedGroups=["inboard_wing","main_wing","wing_tip_original","wing_tip_stitch"];
end
if ~isfield(options,'MaxAxisSteps'), options.MaxAxisSteps=1.5; end
if ~isfield(options,'PSPMaxDistance'), options.PSPMaxDistance=.04; end
validateattributes(options.Order,{'numeric'},{'scalar','integer','>=',2,'<=',8});
validateattributes(options.BatchSize,{'numeric'},{'scalar','positive','integer'});
validateattributes(options.MaxAxisSteps,{'numeric'},{'scalar','positive','finite'});
validateattributes(options.PSPMaxDistance,{'numeric'},{'scalar','positive','finite'});
validateattributes(options.MomentOrigin,{'numeric'},{'real','finite','size',[1 3]});
validateattributes(qInf,{'numeric'},{'scalar','real','finite','positive'});
assert(size(cp,1)==size(source.vertices,1) && numel(anglesDeg)==size(cp,2), ...
    'WingCRM:QuadPSPSize','Cp rows and case count must match source geometry and angles.');
assert(size(quads.faces,2)==4 && islogical(voxelMap),'WingCRM:QuadPSPInput','Expected native voxel quads and a logical voxel map.');

vertices=double(quads.vertices);
faces=double(quads.faces);
nc=size(cp,2); nn=size(vertices,1); nf=size(faces,1);
[ny,nx,nz]=size(voxelMap);
dims=[nx ny nz];
[origin,edges]=WingCRM_BoxEdges(bBox);
steps=edges./dims.';
stepLength=vecnorm(steps,2,2);
directions=steps./stepLength;
logicalVertices=(vertices-origin)/steps;
% Include artificial faces in the intersection search so they occlude skin.
skinLoaded=ismember(skin.groupNames(skin.faceGroupID),options.LoadedGroups);
skinIndex=makeIndex(double(skin.vertices),double(skin.faces),options.MaxAxisSteps*max(stepLength));
sFaces=double(source.faces(ismember(source.faceBlockID,[3 4 5]),:));
pspIndex=makeIndex(double(source.vertices),sFaces,options.PSPMaxDistance);

loads=zeros(nn,3,nc);
nodeArea=zeros(nn,nc);
faceArea=zeros(nf,nc);
faceLowerMissingArea=zeros(nf,nc);
expected=false(nn,nc);
surfaceForce=zeros(nc,3); surfaceMoment=surfaceForce;
geometryArea=0; missingArea=zeros(nc,1);
facePlane=zeros(nf,1); faceAxis=zeros(nf,1,'uint8');
for first=1:options.BatchSize:nf
    rows=first:min(first+options.BatchSize-1,nf);
    f=faces(rows,:);
    p1=vertices(f(:,1),:); p2=vertices(f(:,2),:);
    p3=vertices(f(:,3),:); p4=vertices(f(:,4),:);
    l1=logicalVertices(f(:,1),:); l2=logicalVertices(f(:,2),:);
    l3=logicalVertices(f(:,3),:); l4=logicalVertices(f(:,4),:);
    [spread,axis]=min(max(max(l1,l2),max(l3,l4))-min(min(l1,l2),min(l3,l4)),[],2);
    assert(all(spread<1e-3),'WingCRM:QuadPSPGrid','Expected unprojected grid-aligned quads.');
    ix=sub2ind(size(l1),(1:numel(axis))',axis);
    plane=round(l1(ix));
    areaVector=cross(p2-p1,p4-p1,2);
    area=vecnorm(areaVector,2,2);
    normal=areaVector./area;
    sense=sign(sum(normal.*directions(axis,:),2));
    facePlane(rows)=plane;
    faceAxis(rows)=uint8(axis);

    % The center is an independent check of whether the face should load.
    [~,centerCp]=sample((p1+p2+p3+p4)/4,(l1+l2+l3+l4)/4,(1:numel(rows))' );
    for k=1:nc
        ids=f(isfinite(centerCp(:,k)),:);
        expected(ids(:),k)=true;
    end
    [fLocal,aLocal,wLocal,bForce,bMoment,bGeometry,bMissing,bLowerMissing]=integrate(options.Order,(1:numel(rows))');
    if options.Order<8
        centerValid=isfinite(centerCp);
        improve=any(centerValid & aLocal==0,2);
        if any(improve)
            % Reintegrate missed faces at higher order, replacing their old
            % contributions. The original weights are never patched by hand.
            selected=find(improve);
            [oF,oA,oN,oForce,oMoment,oGeom,oMiss,oLowerMissing]=integrate(options.Order,selected);
            [nF,nA,nN,nForce,nMoment,nGeom,nMiss,nLowerMissing]=integrate(min(9,2*options.Order+1),selected);
            fLocal(selected,:,:,:)=fLocal(selected,:,:,:)-oF+nF;
            aLocal(selected,:)=aLocal(selected,:)-oA+nA;
            wLocal(selected,:,:)=wLocal(selected,:,:)-oN+nN;
            bForce=bForce-oForce+nForce; bMoment=bMoment-oMoment+nMoment;
            bGeometry=bGeometry-oGeom+nGeom; bMissing=bMissing-oMiss+nMiss;
            bLowerMissing(selected,:)=bLowerMissing(selected,:)-oLowerMissing+nLowerMissing;
        end
    end
    faceArea(rows,:)=aLocal;
    faceLowerMissingArea(rows,:)=bLowerMissing;
    surfaceForce=surfaceForce+bForce; surfaceMoment=surfaceMoment+bMoment;
    geometryArea=geometryArea+bGeometry; missingArea=missingArea+bMissing;
    % Reduce duplicate node IDs inside this batch, then scatter compactly.
    [used,~,local]=unique(f(:));
    for k=1:nc
        values=wLocal(:,:,k);
        nodeArea(used,k)=nodeArea(used,k)+accumarray(local,values(:),[numel(used),1]);
        ids=f(aLocal(:,k)>0,:);
        expected(ids(:),k)=true;
        for component=1:3
            entries=reshape(fLocal(:,:,component,k),[],1);
            loads(used,component,k)=loads(used,component,k)+ ...
                accumarray(local,entries,[numel(used),1]);
        end
    end
end
info.nodeAreaM2=nodeArea;
info.faceAreaM2=faceArea;
info.faceLowerMissingAreaM2=faceLowerMissingArea;
info.expectedNodes=expected;
info.uncoveredNodes=expected & nodeArea<=0;
info.forceN=reshape(sum(loads,1),3,nc).';
info.momentNm=zeros(nc,3);
for k=1:nc
    info.momentNm(k,:)=sum(cross(vertices-options.MomentOrigin,loads(:,:,k),2),1);
end
info.integratedForceN=surfaceForce;
info.integrationMomentNm=surfaceMoment;
info.forceResidualN=info.forceN-surfaceForce;
info.momentOffsetNm=info.momentNm-surfaceMoment;
info.liftN=sum(info.forceN.*[-sind(anglesDeg(:)),zeros(nc,1),cosd(anglesDeg(:))],2);
info.geometryAreaM2=geometryArea;
info.missingPSPAreaM2=missingArea;
info.loadedAreaM2=sum(faceArea,1).';
info.momentOrigin=options.MomentOrigin;
info.faceAxis=faceAxis;
info.facePlane=facePlane;

    function [weights,values,skinPoint,skinNormal]=sample(query,logicalQuery,selected)
        axes=axis(selected);
        senses=sense(selected);
        faceNormal=normal(selected,:);
        dir=directions(axes,:);
        [skinID,distance]=findHit(skinIndex,query,faceNormal,dir,senses,options.MaxAxisSteps*stepLength(axes));
        skinPoint=query+distance.*dir;
        skinNormal=zeros(size(query));
        weights=zeros(size(query,1),1);
        values=nan(size(query,1),nc);
        ids=find(skinID>0);
        ids=ids(skinLoaded(skinID(ids)));
        if isempty(ids), return; end
        logicalHit=logicalQuery(ids,:);
        rowIndex=sub2ind(size(logicalHit),(1:numel(ids))',axes(ids));
        logicalHit(rowIndex)=logicalHit(rowIndex)+distance(ids)./stepLength(axes(ids));
        owned=ownsRay(logicalHit,axes(ids),senses(ids),plane(selected(ids)));
        ids=ids(owned);
        if isempty(ids), return; end
        skinNormal(ids,:)=skinIndex.normal(skinID(ids),:);
        projections=skinNormal(ids,:)*directions.';
        % dA_skin/dA_quad times a normalized squared directional cosine.
        cosine=abs(sum(skinNormal(ids,:).*dir(ids,:),2));
        weights(ids)=area(selected(ids)).*abs(sum(faceNormal(ids,:).*dir(ids,:),2)) .* ...
            cosine./sum(projections.^2,2);
        [si,~,bary]=findHit(pspIndex,skinPoint(ids,:),skinNormal(ids,:),[],[],options.PSPMaxDistance);
        hit=si>0;
        targetIDs=ids(hit);
        sourceNodes=sFaces(si(hit),:);
        bary=bary(hit,:);
        for caseID=1:nc
            p=reshape(cp(sourceNodes(:),caseID),size(sourceNodes));
            values(targetIDs,caseID)=sum(bary.*p,2);
        end
    end

    function owned=ownsRay(pos,axes,signs,ownerPlane)
        owned=true(size(axes));
        for ax=1:3
            subset=find(axes==ax);
            if isempty(subset), continue; end
            x=pos(subset,:);
            pp=ownerPlane(subset);
            side=signs(subset);
            idx=max(1,min(dims,floor(x)+1));
            delta=abs(x(:,ax)-pp);
            better=false(size(subset));
            for shift=-ceil(2*options.MaxAxisSteps):ceil(2*options.MaxAxisSteps)
                if shift==0, continue; end
                test=pp+shift;
                testDist=abs(x(:,ax)-test);
                can=test>=0 & test<=dims(ax) & ...
                    (testDist<delta-1e-9 | (abs(testDist-delta)<=1e-9 & shift<0));
                j=find(can);
                if isempty(j), continue; end
                in=idx(j,:); out=in;
                in(:,ax)=test(j)+(side(j)<0);
                out(:,ax)=test(j)+(side(j)>0);
                activeIn=in(:,ax)>=1 & in(:,ax)<=dims(ax);
                activeOut=out(:,ax)>=1 & out(:,ax)<=dims(ax);
                ii=in(activeIn,:);
                oo=out(activeOut,:);
                activeIn(activeIn)=voxelMap(sub2ind([ny nx nz],ii(:,2),ii(:,1),ii(:,3)));
                activeOut(activeOut)=voxelMap(sub2ind([ny nx nz],oo(:,2),oo(:,1),oo(:,3)));
                better(j)=better(j) | (activeIn & ~activeOut);
            end
            owned(subset)=~better;
        end
    end

    function [out,covered,nArea,F,M,G,L,lowerMissing]=integrate(order,selected)
        [g,w]=gauss01(order);
        count=numel(selected);
        out=zeros(count,4,3,nc);
        covered=zeros(count,nc);
        lowerMissing=zeros(count,nc);
        nArea=zeros(count,4,nc);
        F=zeros(nc,3); M=F; G=0; L=zeros(nc,1);
        for ii=1:numel(g)
            for jj=1:numel(g)
                r=g(ii); s=g(jj);
                N=[(1-r)*(1-s),r*(1-s),r*s,(1-r)*s];
                query=N(1)*p1(selected,:)+N(2)*p2(selected,:)+N(3)*p3(selected,:)+N(4)*p4(selected,:);
                logicalQuery=N(1)*l1(selected,:)+N(2)*l2(selected,:)+N(3)*l3(selected,:)+N(4)*l4(selected,:);
                [a,p,x,normals]=sample(query,logicalQuery,selected);
                a=a*w(ii)*w(jj);
                G=G+sum(a);
                for k=1:nc
                    valid=isfinite(p(:,k));
                    wet=a;
                    wet(~valid)=0;
                    L(k)=L(k)+sum(a(~valid));
                    lowerMissing(:,k)=lowerMissing(:,k)+a.*(~valid & normals(:,3)<0);
                    covered(:,k)=covered(:,k)+wet;
                    nArea(:,:,k)=nArea(:,:,k)+wet.*N;
                    pressure=p(:,k); pressure(~valid)=0;
                    df=-qInf*pressure.*wet.*normals;
                    for component=1:3
                        out(:,:,component,k)=out(:,:,component,k)+df(:,component).*N;
                    end
                    F(k,:)=F(k,:)+sum(df,1);
                    M(k,:)=M(k,:)+sum(cross(x-options.MomentOrigin,df,2),1);
                end
            end
        end
    end
end

function [x,w]=gauss01(order)
j=(1:order-1)';
beta=j./sqrt(4*j.^2-1);
[V,D]=eig(diag(beta,1)+diag(beta,-1),'vector');
[D,i]=sort(D);
x=(D+1)/2;
w=V(1,i).^2;
end

function index=makeIndex(v,f,reach)
a=v(f(:,1),:); u=v(f(:,2),:)-a; w=v(f(:,3),:)-a;
n=cross(u,w,2);
area=vecnorm(n,2,2);
valid=find(isfinite(area) & area>0);
assert(~isempty(valid),'WingCRM:QuadPSPSurface','Expected a usable triangle surface.');
index.normal=n./max(area,realmin);
index.b=cross(w,index.normal,2)./max(area,realmin);
index.c=cross(index.normal,u,2)./max(area,realmin);
index.plane=sum(a.*index.normal,2);
index.b0=sum(a.*index.b,2);
index.c0=sum(a.*index.c,2);
lo=min(a,min(a+u,a+w)); hi=max(a,max(a+u,a+w));
index.origin=min(lo(valid,:),[],1)-reach;
index.step=max(.12,3*reach);
first=floor((lo(valid,:)-reach-index.origin)/index.step)+1;
last=floor((hi(valid,:)+reach-index.origin)/index.step)+1;
index.dims=max(last,[],1);
width=max(last-first,[],1);
bins={}; ids={};
for i=0:width(1)
    for j=0:width(2)
        for k=0:width(3)
            ijk=first+[i j k]; use=all(ijk<=last,2);
            if any(use)
                q=ijk(use,:);
                bins{end+1,1}=sub2ind(index.dims,q(:,1),q(:,2),q(:,3)); %#ok<AGROW>
                ids{end+1,1}=valid(use); %#ok<AGROW>
            end
        end
    end
end
[key,order]=sort(vertcat(bins{:}));
tri=vertcat(ids{:});
index.tri=tri(order);
[index.key,index.first]=unique(key);
index.last=[index.first(2:end);numel(key)+1]-1;
end

function [face,distance,bary]=findHit(index,p,normal,dir,sense,reach)
n=size(p,1);
face=zeros(n,1); distance=zeros(n,1); bary=zeros(n,3);
ijk=floor((p-index.origin)/index.step)+1;
rows=find(all(ijk>=1 & ijk<=index.dims,2));
q=ijk(rows,:);
key=sub2ind(index.dims,q(:,1),q(:,2),q(:,3));
[ok,bins]=ismember(key,index.key);
bins=bins(ok); rows=rows(ok);
for first=1:512:numel(rows)
    take=first:min(first+511,numel(rows));
    rr=rows(take); binsLocal=bins(take);
    counts=index.last(binsLocal)-index.first(binsLocal)+1;
    local=repelem((1:numel(rr))',counts);
    local=local(:);
    offsets=cumsum(counts)-counts;
    starts=repelem(index.first(binsLocal)-offsets,counts);
    inds=starts(:)+(0:sum(counts)-1).';
    row=rr(local); row=row(:);
    tri=index.tri(inds); tri=tri(:);
    normT=index.normal(tri,:);
    align=sum(normal(row,:).*normT,2);
    raw=index.plane(tri)-sum(p(row,:).*normT,2);
    if isempty(dir)
        signed=raw;
        x=p(row,:)+signed.*normT;
        allowed=align>=.5 & abs(signed)<=reach;
    else
        denominator=sum(dir(row,:).*normT,2);
        signed=raw./denominator;
        x=p(row,:)+signed.*dir(row,:);
        allowed=align>0 & denominator.*sense(row)>1e-8 & abs(signed)<=reach(row);
    end
    beta=sum(x.*index.b(tri,:),2)-index.b0(tri);
    gamma=sum(x.*index.c(tri,:),2)-index.c0(tri);
    alpha=1-beta-gamma;
    valid=find(allowed & min(min(alpha,beta),gamma)>=-1e-9 & max(max(alpha,beta),gamma)<=1+1e-9);
    score=abs(signed(valid))-1e-11*align(valid);
    [~,order]=sortrows([local(valid),score],[1 2]);
    valid=valid(order);
    [~,take]=unique(local(valid),'first');
    valid=valid(take); out=row(valid);
    face(out)=tri(valid);
    distance(out)=signed(valid);
    bary(out,:)=[alpha(valid),beta(valid),gamma(valid)];
end
end
