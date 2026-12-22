function ExportTopVoxels_WingCRM(fileName, loads)
	global frame_ meshHierarchy_ fixingCond_ passiveElements_ passiveVoidElements_ nelx_ nely_ nelz_;
	
	fid = fopen(fileName, 'w');
	fprintf(fid, '%s %s %s %s', '#Voxel Model for SGLDBench'); fprintf(fid, '\n');
	fprintf(fid, '%s ', 'Version:'); fprintf(fid, '%.1f\n', 2.0);
	fprintf(fid, '%s ', 'Frame: '); 	
	fprintf(fid, '%.4e %.4e %.4e %.4e %.4e %.4e %.4e %.4e %.4e\n', frame_);
	fprintf(fid, '%s ', 'Resolution:'); 	
	fprintf(fid, '%d %d %d\n', [nelx_ nely_ nelz_]);
	fprintf(fid, '%s %s', 'Density values:');
	densityValuesIncludedOpt = 0;
	fprintf(fid, '%d\n', densityValuesIncludedOpt);
	fprintf(fid, '%s %s ', '#Solid voxels:');
	fprintf(fid, '%d\n', meshHierarchy_(1).numElements);
	fprintf(fid, '%d\n', meshHierarchy_.eleMapBack);
	fprintf(fid, '%s %s ', '#Passive elements:');
	fprintf(fid, '%d\n', numel(passiveElements_));
	if ~isempty(passiveElements_)
		fprintf(fid, '%d\n', meshHierarchy_.eleMapBack(passiveElements_));
	end	
	fprintf(fid, '%s %s ', '#Passive void elements:');
	fprintf(fid, '%d\n', numel(passiveVoidElements_));
	if ~isempty(passiveVoidElements_)
		fprintf(fid, '%d\n', meshHierarchy_.eleMapBack(passiveVoidElements_));
	end		
	fprintf(fid, '%s ', '#Fixations:');
	fprintf(fid, '%d\n', size(fixingCond_,1));		
	if ~isempty(fixingCond_)
		fprintf(fid, '%d %d %d %d\n', [meshHierarchy_.nodMapBack(fixingCond_(:,1)) fixingCond_(:,2:4)]');
	end
	fprintf(fid, '%s ', '#Loads:');
	fprintf(fid, '%d\n', numel(loads));
	for ii=1:numel(loads)
		fprintf(fid, '%s ', '#Force:');
		fprintf(fid, '%d %d\n', [ii size(loads(ii).arr,1)]);
		if ~isempty(loads(ii).arr)
			fprintf(fid, '%d %.4e %.4e %.4e\n', [meshHierarchy_.nodMapBack(loads(ii).arr(:,1)) loads(ii).arr(:,2:4)]');
		end		
	end
	fclose(fid);
end