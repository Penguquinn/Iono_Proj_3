fs = 100000;
txf = 24000;


xx = matGetVariable('AU240109000000_000.mat','data',60*fs,0);
% filt = fir1(2^8,[23000,25000]./(fs/2),"bandpass");
% xx = filtfilt(filt,1,xx);
% figure;
fvec=linspace(-fs/2,fs/2,length(xx));
% plot(fvec,abs(fftshift(fft(xx))))

tstep = 1/fs;
tvec = (0:length(xx)-1).*tstep;
up1 = xx .* conj(exp(1i * 2 * txf * pi .* tvec)).';
filt = fir1(2^8,50/(fs/2),"low");
up1 = filtfilt(filt,1,up1);
up1 = up1 .* exp(1i * 2 * txf * pi .* tvec).';

phi = unwrap(angle(up1));      % unwrapped phase
slope = (phi(end) - phi(1)) / (tvec(end) - tvec(1));
phi_corrected = phi - slope .* tvec.';

phi_n = movmean(phi_corrected,80);  % Assign corrected phase for peak finding

[pks,idx] = findpeaks(phi_n,"MaxPeakWidth",1500,MinPeakDistance=800);
% di = find(diff(idx) == 1000);
di = idx(diff(idx) == 1000);
sp=di(1);
while sp > 1000
    sp = sp-1000;
end


ii = 0;
bit(1) = (sum(phi_corrected(1:sp),1)>=0);
tend = 0;
while tend+1000 <= length(xx)
    tsta = ii*1000 + sp;
    tend = ((ii+1) * 1000)+sp;
    bit_area = phi_corrected(tsta:tend);
    if sum(diff(bit_area)) > 0
        bit(ii+2) = 1;
    else
        bit(ii+2) = 0;
    end
    ii = ii+1;
end


figure;
plot(abs(up1(1:ceil(length(up1)/2))))
figure;
plot(unwrap(phi_corrected(1:ceil(length(up1)/2))))
figure;
plot(fvec,abs(fftshift(fft(up1))))