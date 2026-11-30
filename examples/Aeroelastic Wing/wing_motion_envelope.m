function [Ch, Dh, Dxuh, Ddh] = wing_motion_envelope()
%WING_MOTION_ENVELOPE One-stage plunge and pitch constraint signal.
%   [Ch,Dh,Dxuh,Ddh] = WING_MOTION_ENVELOPE() gives the 2-by-4
%   state selector and absent optional coefficients for
%       [h; alpha] = Ch*x.
%   Output units are [m; rad]. The same matrices apply at every stage;
%   no known input or preceding flap command enters this signal.

Ch = [1, 0, 0, 0;
      0, 1, 0, 0];
Dh = [];
Dxuh = [];
Ddh = [];
end
