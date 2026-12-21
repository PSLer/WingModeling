function Vis_DrawPSPData_WingCRM(surfMesh, cp)
	global pspWingMesh_;
	% surfMesh.faces = mesh.faces(mesh.faceBlockID>=3,:);
	% surfMesh.vertices = mesh.vertices;
	
	colormap('jet')
	hd_0 = patch(surfMesh,'FaceVertexCData',cp, 'FaceColor','interp','EdgeColor','none');
	
	caxis([-max(abs(cp(:))) max(abs(cp(:)))]);
	h = colorbar('southoutside'); t=get(h,'Limits'); 
	set(h,'Ticks',linspace(t(1),t(2),3),'AxisLocation','out');	
	L=cellfun(@(x)sprintf('%.2f',x),num2cell(linspace(t(1),t(2),3)),'Un',0); 
	set(h,'xticklabel',L);	
	
	view(3);
	view(0,30); light;
	axis('equal'); axis('tight'); axis('on');
	xlabel('X'); ylabel('Y'); zlabel('Z');
end
