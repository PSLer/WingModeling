function ShowFEModel()
	global meshHierarchy_;
	global nodeCoords_;
	global passiveElements_ passiveVoidElements_;
	global loadingCond_ fixingCond_;
	
	patch2draw.vertices = meshHierarchy_.boundaryNodeCoords;
	patch2draw.faces = meshHierarchy_.boundaryEleFaces;
	
	hd = patch(patch2draw); hold on;
	if 1 %%Passive elements
		ieNodMat = zeros(numel(passiveElements_),8);
		ieNodMat(:,[4 3 8 7]) = meshHierarchy_.eNodMat(passiveElements_,:);
		ieNodMat(:,[1 2 5 6]) = meshHierarchy_.eNodMat(passiveElements_,:)+1;	
		tmp = ieNodMat(:, [4 3 2 1  5 6 7 8  1 2 6 5  8 7 3 4  5 8 4 1  2 3 7 6])';
		tmp = reshape(tmp,4,6*numel(passiveElements_))';
		a.vertices = nodeCoords_;
		a.faces = tmp;
		hd2 = patch(a);	
	else
		hd2 = [];
	end
	
	if ~isempty(passiveVoidElements_)
		ieNodMat = zeros(numel(passiveVoidElements_),8);
		ieNodMat(:,[4 3 8 7]) = meshHierarchy_.eNodMat(passiveVoidElements_,:);
		ieNodMat(:,[1 2 5 6]) = meshHierarchy_.eNodMat(passiveVoidElements_,:)+1;	
		tmp = ieNodMat(:, [4 3 2 1  5 6 7 8  1 2 6 5  8 7 3 4  5 8 4 1  2 3 7 6])';
		tmp = reshape(tmp,4,6*numel(passiveVoidElements_))';
		a.vertices = nodeCoords_;
		a.faces = tmp;
		hd2B = patch(a);	
	else
		hd2B = [];
	end
	
	if 0 %%Loads
		loadedV = nodeCoords_(loadingCond_(2).arr(:,1),:);
		plot3(loadedV(:,1), loadedV(:,2), loadedV(:,3), '.r');
	else
		hd3 = [];
	end
	
	if 1 %%Fixations
		fixingState = 4*fixingCond_(:,2) + 2*fixingCond_(:,3) + fixingCond_(:,4);
	
		%%X-Y-Z
		fixing_XYZ = find(7==fixingState);
		if ~isempty(fixing_XYZ)
			fixedV = nodeCoords_(fixingCond_(fixing_XYZ,1),:);
			plot3(fixedV(:,1), fixedV(:,2), fixedV(:,3), '.', 'Color', [0 0 0]);
		end
		%%X-Y
		fixing_XY = find(6==fixingState);
		if ~isempty(fixing_XY)
			fixedV = nodeCoords_(fixingCond_(fixing_XY,1),:);
			plot3(fixedV(:,1), fixedV(:,2), fixedV(:,3), '.', 'Color', [1 1 0]);
		end		
		%%X-Z
		fixing_XZ = find(5==fixingState);
		if ~isempty(fixing_XZ)
			fixedV = nodeCoords_(fixingCond_(fixing_XZ,1),:);
			plot3(fixedV(:,1), fixedV(:,2), fixedV(:,3), '.', 'Color', [1 0 1]);
		end		
		%%X
		fixing_X = find(4==fixingState);
		if ~isempty(fixing_X)
			fixedV = nodeCoords_(fixingCond_(fixing_X,1),:);
			plot3(fixedV(:,1), fixedV(:,2), fixedV(:,3), '.', 'Color', [1 0 0]);
		end	
		%%YZ
		fixing_YZ = find(3==fixingState);
		if ~isempty(fixing_YZ)
			fixedV = nodeCoords_(fixingCond_(fixing_YZ,1),:);
			plot3(fixedV(:,1), fixedV(:,2), fixedV(:,3), '.', 'Color', [0 1 1]);
		end	
		%%Y
		fixing_Y = find(2==fixingState);
		if ~isempty(fixing_Y)
			fixedV = nodeCoords_(fixingCond_(fixing_Y,1),:);
			plot3(fixedV(:,1), fixedV(:,2), fixedV(:,3), '.', 'Color', [0 1 0]);
		end	
		%%Z
		fixing_Z = find(1==fixingState);
		if ~isempty(fixing_Z)
			fixedV = nodeCoords_(fixingCond_(fixing_Z,1),:);
			plot3(fixedV(:,1), fixedV(:,2), fixedV(:,3), '.', 'Color', [0 0 1]);
		end			
	end	
	
	view(3);
	set(hd, 'FaceColor', [65 174 118]/255, 'FaceAlpha', 1, 'EdgeColor', 'None');
	set(hd2, 'FaceColor', [100 100 100]/255, 'FaceAlpha', 1, 'EdgeColor', 'None');
	set(hd2B, 'FaceColor', [0 0 255]/255, 'FaceAlpha', 1.0, 'EdgeColor', 'None');
	
	axis('equal'); axis('tight'); axis('on');
	xlabel('X'); ylabel('Y'); zlabel('Z');	
end