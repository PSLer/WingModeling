function meshInput = LoadTriFaceMesh_plyFormat_WingCRM(fileName)
	fid = fopen(fileName, 'r');
	tmp = fscanf(fid, '%s', 1);
	tmp = fscanf(fid, '%s %s %s', 3); 
	tmp = fscanf(fid, '%s %s', 2);
	numNodesTriPly = fscanf(fid, '%d', 1);
	tmp = fscanf(fid, '%s %s %s', 3); 
	tmp = fscanf(fid, '%s %s %s', 3); 
	tmp = fscanf(fid, '%s %s %s', 3);
	tmp = fscanf(fid, '%s %s', 2);
	numElementsTriPly = fscanf(fid, '%d', 1);
	tmp = fscanf(fid, '%s %s %s %s %s', 5);
	tmp = fscanf(fid, '%s', 1);
	nodeCoordsTriPly = fscanf(fid,'%f %f %f',[3,numNodesTriPly])'; 
	eNodMatTriPly = fscanf(fid,'%d %d %d %d',[4,numElementsTriPly]); 
	eNodMatTriPly(1,:) = []; 
	eNodMatTriPly = eNodMatTriPly' + 1;	
	fclose(fid);
	meshInput.vertices = nodeCoordsTriPly;
	meshInput.faces = eNodMatTriPly;
end