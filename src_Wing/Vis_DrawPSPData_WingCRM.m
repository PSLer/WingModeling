function Vis_DrawPSPData_WingCRM(surfMesh, cp)
	global pspWingMesh_;
	% surfMesh.faces = mesh.faces(mesh.faceBlockID>=3,:);
	% surfMesh.vertices = mesh.vertices;
	
	colormap('jet')
	hd_0 = patch(surfMesh,'FaceVertexCData',cp, 'FaceColor','interp','EdgeColor','none');
	
	clim([-max(abs(cp(:))) max(abs(cp(:)))]);
    if 1
	    h = colorbar('southoutside'); t=get(h,'Limits'); 
        set(h,'Ticks',linspace(t(1),t(2),3),'AxisLocation','out');	
	    L=cellfun(@(x)sprintf('%.2f',x),num2cell(linspace(t(1),t(2),3)),'Un',0); 
	    set(h,'xticklabel',L);	        
	    view(3);
	    view(0,30);                 
    else
	    h = colorbar('eastoutside'); t=get(h,'Limits'); 
        set(h,'Ticks',linspace(t(1),t(2),3),'AxisLocation','out');	
	    L=cellfun(@(x)sprintf('%.2f',x),num2cell(linspace(t(1),t(2),3)),'Un',0); 
	    set(h,'xticklabel',L);	
        view(0,90); 
        % view(-105,17); 
        % view(-105,-17); 
        % view(az,el); pos = [cosd(el)*cosd(az), cosd(el)*sind(az), sind(el)];
        % h = light('Position', pos, 'Style', 'infinite');
        h = light; pos = h.Position;
        set(gca, 'FontName', 'Times New Roman', 'FontSize', 30);
        % h = findobj(gca, 'Type', 'light'); h(1).Style = 'infinite'; h(1).Position = [0 1 1];        
    end
	axis('equal'); axis('tight'); axis('on');
	xlabel('X'); ylabel('Y'); zlabel('Z');    
end
