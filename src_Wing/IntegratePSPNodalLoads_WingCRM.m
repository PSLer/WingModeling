function [nodalLoads,info] = IntegratePSPNodalLoads_WingCRM(mesh,cp,qInf,anglesDeg,momentOrigin)
% Consistent P1 nodal loads from measured Cp on the original WB wing blocks.
% nodalLoads(i,:,k) is [Fx Fy Fz] in N at mesh.vertices(i,:) for case k.
% Faces with any missing Cp are excluded and their area is reported.
if nargin<5, momentOrigin=[0 0 0]; end
validateattributes(qInf,{'numeric'},{'real','finite','scalar','positive'});
validateattributes(anglesDeg,{'numeric'},{'real','finite','vector','numel',size(cp,2)});
validateattributes(momentOrigin,{'numeric'},{'real','finite','size',[1 3]});
v=double(mesh.vertices);
assert(size(cp,1)==size(v,1),'WingCRM:PressureSize','Cp rows must match the vertex rows.');
wingFaceIDs=find(ismember(mesh.faceBlockID,[3 4 5]));
f=double(mesh.faces(wingFaceIDs,:));
a=v(f(:,1),:); b=v(f(:,2),:); c=v(f(:,3),:);
areaVector=cross(b-a,c-a,2)/2;
area=vecnorm(areaVector,2,2);
assert(all(isfinite(area)) && any(area>0),'WingCRM:PressureSurface','Invalid wing integration surface.');
nodalLoads=zeros(size(v,1),3,size(cp,2));
info.qInfPa=qInf;
info.anglesDeg=anglesDeg(:);
info.momentOrigin=momentOrigin;
info.totalWingAreaM2=sum(area);
info.loadedFaceMask=false(size(mesh.faces,1),size(cp,2));
% Independent quadrature for integrated force and moment checks.
quadrature=[2/3 1/6 1/6;1/6 2/3 1/6;1/6 1/6 2/3];
for k=1:size(cp,2)
    faceCp=reshape(cp(f(:),k),size(f));
    ok=all(isfinite(faceCp),2) & area>0;
    info.loadedFaceMask(wingFaceIDs(ok),k)=true;
    info.loadedAreaM2(k,1)=sum(area(ok));
    info.missingAreaM2(k,1)=sum(area(~ok));
    ff=f(ok,:);
    p=faceCp(ok,:);
    av=areaVector(ok,:);
    force=zeros(size(v,1),3);
    for j=1:3
        % Integral of N_j * Cp on a linear triangle.
        fj=(-qInf/12)*(sum(p,2)+p(:,j)).*av;
        for axis=1:3
            force(:,axis)=force(:,axis)+accumarray(ff(:,j),fj(:,axis),[size(v,1),1]);
        end
    end
    nodalLoads(:,:,k)=force;
    F=zeros(1,3); M=zeros(1,3);
    for j=1:3
        N=quadrature(j,:);
        point=N(1)*a(ok,:)+N(2)*b(ok,:)+N(3)*c(ok,:);
        df=(-qInf/3)*(p*N.').*av;
        F=F+sum(df,1);
        M=M+sum(cross(point-momentOrigin,df,2),1);
    end
    fn=sum(force,1);
    mn=sum(cross(v-momentOrigin,force,2),1);
    info.forceN(k,:)=F;
    info.momentNm(k,:)=M;
    info.forceResidualN(k,:)=fn-F;
    info.momentResidualNm(k,:)=mn-M;
    % Body axes: +X downstream, +Z upward. At positive AoA the
    % freestream direction is [cos(alpha),0,sin(alpha)] in body axes.
    liftDirection=[-sind(anglesDeg(k)),0,cosd(anglesDeg(k))];
    info.liftDirection(k,:)=liftDirection;
    info.liftN(k,1)=dot(F,liftDirection);
end
info.coverage=info.loadedAreaM2/info.totalWingAreaM2;
end
