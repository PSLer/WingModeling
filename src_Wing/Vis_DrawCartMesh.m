function hd = Vis_DrawCartMesh()
	global meshHierarchy_;
	global nodeCoords_;
	
	patch2draw.vertices = meshHierarchy_.boundaryNodeCoords;
	patch2draw.faces = meshHierarchy_.boundaryEleFaces;
	
	hd = patch(patch2draw);
	view(3);
	set(hd, 'FaceColor', [65 174 118]/255, 'FaceAlpha', 1, 'EdgeColor', 'k');
	axis('equal'); axis('tight'); axis('on');
	xlabel('X'); ylabel('Y'); zlabel('Z');
end