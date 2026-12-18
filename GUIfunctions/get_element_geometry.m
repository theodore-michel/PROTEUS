function El = get_element_geometry(Transducer)
%GET_ELEMENT_GEOMETRY Element positions of a linear or curved array.
%
% El = GET_ELEMENT_GEOMETRY(Transducer) returns a struct with fields:
% - x:      axial coordinates of the element centres (N-by-1) [m]
% - y:      lateral coordinates of the element centres (N-by-1) [m]
% - theta:  angle of the element normals with the x axis (N-by-1) [rad]
% - width:  active (transmitting) width of each element,
%           Transducer.ElementWidth [m]
% - span:   width of the surface modelled for each element, along the array
%           surface: the integration points cover it [m]
% - sourceScale: fraction of the modelled element surface (span) that
%           transmits, width/span [-]. A modelling correction, not a
%           property of the transducer: 1 for a linear array (the kerf is
%           left out of the geometry), w/p for a curved array (kerf-free
%           geometry). It scales the quadrature weights, hence the transmit
%           source (see get_transducer_integration_points).
% - faceWidth: width of the transducer face along the array surface,
%           (N-1)*p + w [m]
% - fillFraction: fraction of the face that radiates, N*w/faceWidth [-].
%           A property of the transducer, independent of the model. Same
%           convention for linear and curved arrays, as in the
%           transducer characterization (element impulse response
%           = face-averaged pressure/(voltage*fillFraction)). PROTEUS
%           radiates over the area N*w*H for both shapes (fillFraction of
%           the face), so a characterized impulse response needs no
%           further correction. Do not apply fillFraction to the source.
% - Radius: radius of curvature (Inf for a linear array) [m]
% - Apex:   axial coordinate of the centre of the array surface [m]
% - Center: axial coordinate of the centre of curvature (-Inf for a
%           linear array) [m]
% - ThetaMax: half the angular aperture of a curved array (0 for a linear
%           array) [rad]
%
% This function is the single definition of the array geometry, used by
% the transmit delays, the simulation domain, the integration points, the
% medium and the delay-and-sum reconstruction.
%
% CONVENTIONS (x axial, y lateral, z elevation):
% Linear array: the elements lie in the plane x = 0 and are centred about
% y = 0. Each element is modelled over its active width (span = width),
% and the kerf between elements is left out.
% Curved array (Transducer.Configuration = 'Curved'): the elements are a
% uniform subdivision of an arc of radius R, without kerf: element i spans
% the angles theta_i -/+ p/(2R), with theta_i = p*(i-(N+1)/2)/R and p the
% pitch (span = p). Only the fraction sourceScale = ElementWidth/p of this
% surface transmits: the quadrature weights of the integration points, and
% hence the transmit source, are scaled by it (see
% get_transducer_integration_points), so the transmitting area N*w*H is
% the same as for a linear array with the same elements. The kerf itself
% is not resolved: it is smaller than a grid cell, and the lens changes the
% projected surface anyway. The two outer edges of the array lie at x = 0,
% so the centre of curvature lies at x = -R*cos(N*p/(2R)) and the centre of
% the array surface (apex) at x = R - R*cos(N*p/(2R)).
%
% Element 1 has the most negative lateral coordinate.

N = Transducer.NumberOfElements;
p = Transducer.Pitch;
w = Transducer.ElementWidth;
i = (1:N)';

if is_curved(Transducer)
    R = Transducer.Radius;
    if ~(isscalar(R) && isfinite(R) && R > 0)
        error('get_element_geometry:invalidRadius', ...
            'A curved array needs a positive finite Transducer.Radius.')
    end
    thetaMax = N*p/(2*R);
    if thetaMax >= pi/2
        error('get_element_geometry:invalidRadius', ...
            ['The arc of the curved array (N*Pitch) must be shorter ' ...
            'than pi*Radius.'])
    end
    if ~(isscalar(w) && w > 0 && w <= p)
        error('get_element_geometry:invalidElementWidth', ...
            ['A curved array needs 0 < Transducer.ElementWidth <= ' ...
            'Transducer.Pitch.'])
    end
    xc = -R*cos(thetaMax);         % Axial position of centre of curvature

    El.theta    = p*(i-(N+1)/2)/R;
    El.x        = xc + R*cos(El.theta);
    El.y        = R*sin(El.theta);
    El.width    = w;
    El.span     = p;
    El.sourceScale = w/p;
    El.Radius   = R;
    El.Apex     = xc + R;
    El.Center   = xc;
    El.ThetaMax = thetaMax;
else
    El.theta    = zeros(N,1);
    El.x        = zeros(N,1);
    El.y        = (i-(N+1)/2)*p;
    El.width    = w;
    El.span     = w;
    El.sourceScale = 1;
    El.Radius   = Inf;
    El.Apex     = 0;
    El.Center   = -Inf;
    El.ThetaMax = 0;
end

% Fill fraction of the face (convention of the transducer characterization):
El.faceWidth    = (N-1)*p + w;
El.fillFraction = N*w/El.faceWidth;

end

function tf = is_curved(Transducer)
tf = isfield(Transducer,'Configuration') && ...
    strcmp(Transducer.Configuration,'Curved');
end
