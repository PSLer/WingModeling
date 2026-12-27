clear all; clc;
addpath('./src_Wing/');

%% View the original CRM PLOT3D geometry and the extracted half-wing.


%% Read both meshes in the same metric frame.
originInch = [993.36176422525671 121 120.0556458883249];
p3dMesh = LoadPSPData_WingCRM('./data/CRM_WB.formatted.p3d',[],originInch);
wingMesh = LoadTriFaceMesh_objFormat_WingCRM('./data/CRM_WB_half_wing_Original_m.obj');

%% Show the original blocks and the closed half-wing.

figure;
patch('Vertices',p3dMesh.vertices,'Faces',p3dMesh.faces, ...
    'FaceVertexCData',p3dMesh.faceBlockID(:),'FaceColor','flat','EdgeColor','none');
axis('equal'); axis('tight');
view(3);
view(0,90); 
h = light; pos = h.Position;
xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
colormap(lines(max(p3dMesh.faceBlockID)));
set(gca, 'FontName', 'Times New Roman', 'FontSize', 30);


figure;
patch('Vertices',wingMesh.vertices,'Faces',wingMesh.faces, ...
    'FaceVertexCData',wingMesh.faceGroupID(:),'FaceColor','flat','EdgeColor','none');
axis('equal'); axis('tight');
% view(3);
% view(0,90);
view(45,25);
% h = light; pos = h.Position;
xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
colormap(lines(max(wingMesh.faceGroupID)));
set(gca, 'FontName', 'Times New Roman', 'FontSize', 30);

% fig = figure('Name','Original NASA CRM geometry','Color','w');
% layout = tiledlayout(fig,1,2);
% drawSurface(nexttile(layout),p3dMesh,p3dMesh.faceBlockID,'Original PLOT3D wing/body');
% drawSurface(nexttile(layout),wingMesh,wingMesh.faceGroupID,'Extracted and closed half-wing');

% function drawSurface(ax,mesh,groups,caption)
    % patch(ax,'Vertices',mesh.vertices,'Faces',mesh.faces, ...
        % 'FaceVertexCData',groups(:),'FaceColor','flat','EdgeColor','none');
    % axis(ax,'equal');
    % axis(ax,'tight');
    % view(ax,3);
    % xlabel(ax,'X (m)'); ylabel(ax,'Y (m)'); zlabel(ax,'Z (m)');
    % title(ax,caption);
    % colormap(ax,lines(max(groups)));
% end
