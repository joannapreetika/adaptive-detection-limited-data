function p = steer(N, theta)
% STEER  ULA steering vector, d = lambda/2, theta in degrees (0 = broadside).
%   p = steer(N, theta)  ->  N x 1,  p(n) = exp(j*pi*(n-1)*sin(theta))
n = (0:N-1).';
p = exp(1j*pi*n*sind(theta));
end
