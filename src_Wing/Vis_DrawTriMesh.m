function hd = Vis_DrawTriMesh(triMesh, showBbox, entityBycolor)
	global bBox_;
	
	geometry = {'Vertices',triMesh.vertices,'Faces',triMesh.faces};
	if isempty(entityBycolor)
		hd = patch(geometry{:},'FaceColor',[200 200 200]/255,'EdgeColor','none');
	elseif (ischar(entityBycolor) || isstring(entityBycolor)) && strcmp(entityBycolor,'faceGroups')
		hd = patch(geometry{:},'FaceVertexCData',double(triMesh.faceGroupID), ...
			'CDataMapping','direct','FaceColor','flat','EdgeColor','none');
		colormap(gca,lines(numel(triMesh.groupNames)));
		clim([.5,numel(triMesh.groupNames)+.5]);
		cb = colorbar;
		cb.Ticks = 1:numel(triMesh.groupNames);
		cb.TickLabels = strrep(triMesh.groupNames,'_',' ');
	else
		colormap('parula')
		hd = patch(geometry{:},'FaceVertexCData',entityBycolor, 'FaceColor','interp','EdgeColor','none');
	end
	if showBbox
		bb.vertices = bBox_.vertices;
		eNodConnect = bBox_.eNodMat;
		patchIndices = eNodConnect(1,[4 3 2 1  5 6 7 8  1 2 6 5  8 7 3 4  5 8 4 1  2 3 7 6])';
		patchIndices = reshape(patchIndices(:), 4, 6)';
		bb.faces = patchIndices;
		hold on;
		hd2 = patch(bb);
		set(hd2, 'FaceColor', 'None', 'EdgeColor', 'b', 'LineWidth', 3);
	end
	view(3);
	
	% view(-90,40); light
	axis('equal'); axis('tight'); axis('on');
	xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 30);
end