function [cornerPot, boxEdges] = WingCRM_BoxEdges(bBox)
	corners = bBox.vertices(bBox.eNodMat,:);
	% The pipeline starts at local hex corner 4 (physical wingtip side).
	cornerPot = corners(4,:);
	boxEdges = corners([3 1 8],:) - cornerPot;
end