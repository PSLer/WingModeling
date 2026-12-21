function ShowLoadingCondition_simMesh(surfMesh, loadingCondToBeShow, sampsStep)
	global meshHierarchy_ nodeCoords_;
	
	
	samps = 1:sampsStep:size(loadingCondToBeShow.arr,1); samps = samps(:);
	ampFact = min(meshHierarchy_.eleSize(:) .* [meshHierarchy_.resX; meshHierarchy_.resY; meshHierarchy_.resZ]);
	
	hd_0 = patch(surfMesh, 'FaceColor', [200 200 200]/255, 'EdgeColor', 'none');
	
	lB = 0.2;
	uB = 1.0;
	amps = struct('arr', [], 'scalingFac', 1); 
	amps.arr = vecnorm(loadingCondToBeShow.arr(:,2:end),2,2)';
	maxAmp = max([amps.arr]);
	minAmp = min([amps.arr]);
	if abs(minAmp-maxAmp)/(minAmp+maxAmp)>0.1
		if minAmp/maxAmp>lB/uB, lB = minAmp/maxAmp; end
		amps.scalingFac = lB + (uB-lB)*(amps.arr'-minAmp)/(maxAmp-minAmp);
	end	 
	%%Show the first Load step
	loadingDirVec = loadingCondToBeShow(1).arr(:,2:end)./amps.arr' .* amps.scalingFac;
	coordLoadedNodes = nodeCoords_(loadingCondToBeShow(1).arr(:,1),:);
	amplitudesF = ampFact/2 * loadingDirVec;
	hold on; hd2 = quiver3(coordLoadedNodes(samps,1), coordLoadedNodes(samps,2), coordLoadedNodes(samps,3), ...
							amplitudesF(samps,1), amplitudesF(samps,2), amplitudesF(samps,3), ...
								0, 'Color', [255 127 0.0]/255, 'LineWidth', 2, 'MaxHeadSize', 1, 'MaxHeadSize', 1);
	hold on; hd3 = plot3(coordLoadedNodes(samps,1), coordLoadedNodes(samps,2), coordLoadedNodes(samps,3), '.', 'LineWidth', 2, 'MarkerSize', 6, 'Color', [128 0 128]/255);
	
	view(0,30); %light;
	axis('equal'); axis('tight'); axis('on');
	xlabel('X'); ylabel('Y'); zlabel('Z');	
end
