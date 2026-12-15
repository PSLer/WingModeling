function [voxelizedModel, boundaryMeshQuad] = VoxelizeDomain_WingCRM(resCtrl, resScaling, varargin)
	global nelx_ nely_ nelz_;
	global inputSurfaceTriMesh_ bBox_;
	
	[cornerPot, boxEdges] = WingCRM_BoxEdges(bBox_);
	boxLengths = vecnorm(boxEdges,2,2).';
	elementSize = boxLengths(2) / resCtrl;
	dimensionResolutions = max(1, round(boxLengths/elementSize .* resScaling(:).'));
	nelx_ = dimensionResolutions(1);
	nely_ = dimensionResolutions(2);
	nelz_ = dimensionResolutions(3);

	triSurfaceMesh = inputSurfaceTriMesh_;
	resolution3D = [nely_, nelx_, nelz_];
	morphedBoundingBox = bBox_;
	voxelizedModel = Voxelizer_Tailored_GPT(triSurfaceMesh, resolution3D, morphedBoundingBox, cornerPot);
	
	boundaryMeshQuad = GenerateCartesianMesh3D_WingCRM(voxelizedModel);	
end


