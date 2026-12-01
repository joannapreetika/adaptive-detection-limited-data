function R = make_cov(N, sigma2, theta_j, jnr_dB)
% MAKE_COV  Model A: R = sigma2*I + sum_j sigma2*10^(JNR_j/10) a(theta_j) a(theta_j)^H
%   jnr_dB may be a scalar (same JNR for all jammers) or one value per jammer.
R = sigma2*eye(N);
if isscalar(jnr_dB), jnr_dB = jnr_dB*ones(size(theta_j)); end
for j = 1:numel(theta_j)
    a = steer(N, theta_j(j));
    R = R + sigma2*10^(jnr_dB(j)/10)*(a*a');
end
end
