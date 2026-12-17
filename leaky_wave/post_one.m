function post_one(variant, rf)
% openEMS Matlab interface: set OPENEMS_MATLAB to its folder or put it on the path
if ~isempty(getenv('OPENEMS_MATLAB')), addpath(getenv('OPENEMS_MATLAB')); end
addpath(fileparts(mfilename('fullpath')));
res = lw_tile_sim(variant, rf, runs_root(), true);
i28 = find(res.f >= 28e9, 1);
fprintf('POST %s rf=%g cells=%d\n', variant, rf, res.ncells);
fprintf('ZL(28GHz)=%.2f ohm  eps_eff(28GHz)=%.4f\n', real(res.ZL(i28)), (real(res.beta(i28))*299792458/(2*pi*28e9))^2);
[m, j] = min(abs(res.s11));
fprintf('S11 min %.2f dB at %.2f GHz; S11(28)=%.2f dB\n', 20*log10(m), res.f(j)/1e9, 20*log10(abs(res.s11(i28))));
fprintf(' f   D_dBi  eff   G_dBi  Greal  theta\n');
disp([res.ff'/1e9 10*log10(res.Dmax') res.eff_rad' res.G_dBi' res.Greal_dBi' res.theta_peak_xz']);
end

function d = runs_root()
% run folder: LW_RUNS if set, else a folder in tempdir
d = getenv('LW_RUNS');
if isempty(d), d = fullfile(tempdir, 'lw_tile'); end
end
