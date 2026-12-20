function figureHandle = Vis_DrawPSPData_WingCRM(mesh,cp,angles)
	if 1
		surfMesh.faces = mesh.faces(mesh.faceBlockID>=3,:);
		surfMesh.vertices = mesh.vertices;
		
		figure;
		colormap('jet')
		hd_0 = patch(surfMesh,'FaceVertexCData',cp(:,1), 'FaceColor','interp','EdgeColor','none');
		
		h = colorbar; t=get(h,'Limits');
		% caxis([-max(abs(cp(:,1))) max(abs(cp(:,1)))]);
		h = colorbar; t=get(h,'Limits'); 
		set(h,'Ticks',linspace(t(1),t(2),3),'AxisLocation','out');	
		L=cellfun(@(x)sprintf('%.2f',x),num2cell(linspace(t(1),t(2),3)),'Un',0); 
		set(h,'xticklabel',L);	
		
		view(3);
		axis('equal'); axis('tight'); axis('on');
		xlabel('X'); ylabel('Y'); zlabel('Z');
		title('Attack angle: 0 degree')
		
		figure;
		colormap('jet')
		hd_4 = patch(surfMesh,'FaceVertexCData',cp(:,2), 'FaceColor','interp','EdgeColor','none');
		
		h = colorbar; t=get(h,'Limits');
		% caxis([-max(abs(cp(:,2))) max(abs(cp(:,2)))]);
		h = colorbar; t=get(h,'Limits'); 
		set(h,'Ticks',linspace(t(1),t(2),3),'AxisLocation','out');	
		L=cellfun(@(x)sprintf('%.2f',x),num2cell(linspace(t(1),t(2),3)),'Un',0); 
		set(h,'xticklabel',L);	
		
		view(3);
		axis('equal'); axis('tight'); axis('on');
		xlabel('X'); ylabel('Y'); zlabel('Z');
		title('Attack angle: 4 degree')		
	else
		% Shared scale across both sides and cases, with missing triangles in gray.
		assert(size(cp,1)==size(mesh.vertices,1) && numel(angles)==size(cp,2));
		vertices = mesh.vertices;
		faces = mesh.faces(mesh.faceBlockID>=3,:);
		n = cross(vertices(faces(:,2),:)-vertices(faces(:,1),:), ...
			vertices(faces(:,3),:)-vertices(faces(:,1),:),2);
		upper = n(:,3)>0;
		data = cp(mesh.vertexBlockID>=3,:);
		limit = max(abs(data(isfinite(data))));
		assert(~isempty(limit),'WingCRM:PSPPlot','The plotted wing blocks have no measured data.');
		limit = max(limit,eps);
		figureHandle = figure('Name','NASA CRM pressure-sensitive paint');
		layout = tiledlayout(2,size(cp,2),'TileSpacing','compact','Padding','compact');
		for row=1:2
			for k=1:size(cp,2)
				ax=nexttile(layout);
				f=faces(upper==(row==1),:);
				values=cp(:,k);
				missing=any(~isfinite(values(f)),2);
				if any(missing)
					patch(ax,'Vertices',vertices,'Faces',f(missing,:), ...
						'FaceColor',[.57 .59 .62],'EdgeColor','none');
				end
				hold(ax,'on');
				patch(ax,'Vertices',vertices,'Faces',f(~missing,:), ...
					'FaceVertexCData',values,'FaceColor','interp','EdgeColor','none');
				view(ax,2); axis(ax,'equal','tight'); clim(ax,[-limit limit]);
				side={'Upper','Lower'};
				title(ax,sprintf('%s surface | %g deg',side{row},angles(k)));
				xlabel(ax,'X (m)'); ylabel(ax,'Y (m)');
			end
		end
		c = [linspace(.10,1,128)' linspace(.26,1,128)' linspace(.61,1,128)'; ...
			linspace(1,.70,128)' linspace(1,.12,128)' linspace(1,.10,128)'];
		colormap(figureHandle,c);
		cb=colorbar(ax);
		cb.Layout.Tile='east';
		cb.Label.String='C_p';
		title(layout,'NASA CRM PSP, Mach 0.85 | Gray = missing measurement');	
	end
end
