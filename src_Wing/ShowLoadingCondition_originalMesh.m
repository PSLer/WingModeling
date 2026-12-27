function ShowLoadingCondition_originalMesh(surfMesh, loadingCondToBeShow, sampsStep)
	global meshHierarchy_ nodeCoords_;
	
	samps = 1:sampsStep:size(loadingCondToBeShow,1); samps = samps(:);
	ampFact = min(meshHierarchy_.eleSize(:) .* [meshHierarchy_.resX; meshHierarchy_.resY; meshHierarchy_.resZ]);
	
	hd_0 = patch(surfMesh, 'FaceColor', [200 200 200]/255, 'EdgeColor', 'none');
	
	lB = 0.2;
	uB = 1.0;
	amps = struct('arr', [], 'scalingFac', 1); 
	amps.arr = vecnorm(loadingCondToBeShow,2,2)';
	maxAmp = max([amps.arr]);
	minAmp = min([amps.arr]);
	if abs(minAmp-maxAmp)/(minAmp+maxAmp)>0.1
		if minAmp/maxAmp>lB/uB, lB = minAmp/maxAmp; end
		amps.scalingFac = lB + (uB-lB)*(amps.arr'-minAmp)/(maxAmp-minAmp);
	end	 
	%%Show the first Load step
	loadingDirVec = loadingCondToBeShow./amps.arr' .* amps.scalingFac;
	coordLoadedNodes = surfMesh.vertices;
	amplitudesF = ampFact/2 * loadingDirVec;
	hold on; hd2 = quiver3(coordLoadedNodes(samps,1), coordLoadedNodes(samps,2), coordLoadedNodes(samps,3), ...
							amplitudesF(samps,1), amplitudesF(samps,2), amplitudesF(samps,3), ...
								0, 'Color', [255 127 0.0]/255, 'LineWidth', 2, 'MaxHeadSize', 1, 'MaxHeadSize', 1);
	view(0,30); %light;
	axis('equal'); axis('tight'); axis('on');
	xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 30);
end
