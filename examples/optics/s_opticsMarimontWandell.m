% s_OpticsMarimontWandell
%
% SkipFile
%
% Description:
%    This script shows the Marimont-Wandell OTF and corresponding PSF.
%    It also compares the original way that isetbio computed the psf from
%    the OTF with the current method.
%
%    The current method follows Matlab FFT conventions: the OTF is stored
%    with DC at the upper left and the psf is fftshift(ifft2(OTF)). The
%    original method used fft2 on an OTF stored with DC at the center.
%    For the Marimont-Wandell optics the two methods give the same PSF,
%    to numerical precision. In general they give PSFs that are 180
%    degree rotations of each other, so they differ for a PSF that is not
%    symmetric, such as one from wavefront optics with odd aberrations.
%
%    The PSF has small negative values at some wavelengths, about 4% of its
%    peak at most. Neither method removes them.
%
%    The plot of the OTF looks quite similar to Figure 3 of M-W, last we
%    checked which was not recently.
%
%    A plot of the LSF is not so close to Figure 4 of the M-W paper, with a
%    "peakier" LSF obtained by the current code. The LSF is computed from
%    the OTF using code separate from that which computes the PSF.  The LSF
%    computation is in oiPlot, and looks like it uses the right Matlab
%    conventions.
%
%    Note that the optics must be created with 'human mw'. A call to
%    oiCreate('human') returns wavefront optics based on the Thibos
%    measurements, not the Marimont-Wandell optics.
%
% This is old but now at least runs.
%
% 03/31/18  dhb  Wrote it.
% 10/26/18  dhb  Another try.
% 12/15/26  dhb+Claude  Use 'human mw' optics, fix fftshift for odd sample
%                counts, and compare PSFs without clipping negatives.

%% Clear
ieInit;

%% Get Marimont-Wandell optics
%
% These are computed as the OTF, following
% the M-W paper.  Routine humanCore is key,
% see also humanAchromaticOTF.  The OTF has
% 1 (DC) in the upper left at each wavelength,
% as we expect.
oi = oiCreate('human mw');
optics = oiGet(oi,'optics');
OTFMarimontWandell = optics.OTF;

%% Plot the OTF
%
% Compare with Figure 3 of M-W. Note that
% here frequency is in cycles per mm and that
% 1 cyc/deg is about 3 cycles mm.  Set the
% axis cutoff to 100 cycles/mm to correspond
% to the 30 cycles/deg in Figure 3.
oiPlot(oi,'otf wavelength');
xlim([0 100]);
view([31.5 25.5]);

%% Plot the LSF
%
% Compare with Figure 4 of M-W. 
% Axis of +/- 150 um is about +/-
% 0.5 deg.
oiPlot(oi,'ls wavelength');
xlim([-150 150]);
zlim([-0.1 0.6]);
view([19.5 19.5]);

% Get number of samples
nSamples = size(OTFMarimontWandell.OTF,1);
centerSample = floor(nSamples/2)+1;

%% Convert to PSF the ISETBIO way
%
% opticsGet(optics,'psf data') returns fftshift(ifft2(OTF)) at each
% wavelength. The stored OTF has DC at the upper left, which is where
% ifft2 expects it, and the fftshift puts the peak of the PSF at the
% center sample.
%
% The PSF is returned as computed. It has unit volume, and it has some
% small negative values, which are left in place. Here we do the same
% calculation by hand and check that we get the same answer.
tmp = opticsGet(optics,'psf data');
PSFISETBio = tmp.psf;
maxFracNegative = 0;
for ww = 1:size(PSFISETBio,3)
    psfISETBio = PSFISETBio(:,:,ww);
    if (abs(sum(psfISETBio(:))-1) > 1e-10)
        error('PSF does not have volume of 1');
    end

    % ifftshift inverts fftshift for any number of samples. Two fftshifts
    % in a row are the identity only when the number of samples is even.
    temp = OTFMarimontWandell.OTF(:,:,ww);
    temp1 = ifftshift(fftshift(temp));
    if (any(temp(:) ~= temp1(:)))
        error('ifftshift does not invert fftshift');
    end

    % This is the calculation. The raw psf has unit volume, which it
    % should, and is real to numerical precision.
    psf = fftshift(ifft2(temp));
    if (abs(sum(psf(:))-1) > 1e-10)
        fprintf('Raw ISETBio PSF does not have unit volume\n');
    end
    if (any(abs(imag(psf(:))) > 1e-10))
        error('Computed psf is not sufficiently real');
    end
    psf = real(psf);
    if (max(psf(:)) <= 0)
        error('Computed PSF has no positive values.  This is not good.');
    end

    % Keep track of how negative the PSF gets, relative to its peak.
    if (min(psf(:)) < 0 && abs(min(psf(:)))/max(psf(:)) > maxFracNegative)
        maxFracNegative = abs(min(psf(:)))/max(psf(:));
    end

    % Check that we get the same answer, negative values included.
    if (max(abs(psfISETBio(:) - psf(:))) > 1e-6*max(psfISETBio(:)))
        error('Cannot do same calculation two ways');
    end
    PSFCheck(:,:,ww) = psf;

end
fprintf('Maximum fractional negative PSF in ISETBio method: %f\n',maxFracNegative);

%% Do it manually, the way it was coded.
%
% The original isetbio implementation used fft2 rather than ifft2.
% And the OTF was stored from DC at center using fftshift rather than
% ifftshift.  The fftshift in the arg to fft2 below reproduces that
% storage, and the ifftshift puts DC back at the upper left for fft2. The
% pair must be ifftshift(fftshift()), not two fftshifts: two fftshifts
% leave DC off by one sample when the number of samples is odd.
%
% fft2 and ifft2 of the same array differ by a scale factor (the number
% of samples) and a reversal of each spatial axis about the DC sample.
% So after normalization the two methods give PSFs that are 180 degree
% rotations of each other, and that are the same when the PSF is
% symmetric, as it is here.
%
% Negative values are left in place, to match the current method above.
maxFracNegative = 0;
PSFOrig = zeros(size(OTFMarimontWandell.OTF));
for ww = 1:size(OTFMarimontWandell.OTF,3)
    % Get PSF the original isetbio way. Note that the raw psf does not have
    % unit volume with this method.
    psfOrig = fftshift(fft2(ifftshift(fftshift(OTFMarimontWandell.OTF(:,:,ww)))));
    if (abs(sum(psfOrig(:))-1) < 1e-3)
        fprintf('Orig PSF does have unit volume\n');
    end

    % Check for imag values and take the real part. This was not done in
    % the original isetbio implementation. The tolerance is relative to
    % the peak because the raw psf is not normalized.
    if (any(abs(imag(psfOrig(:))) > 1e-10*max(abs(psfOrig(:)))))
        error('Computed psf is not sufficiently real');
    end
    psfOrig = real(psfOrig);

    % Keep track of how negative the PSF gets, relative to its peak.
    if (min(psfOrig(:)) < 0 && abs(min(psfOrig(:)))/max(psfOrig(:)) > maxFracNegative)
        maxFracNegative = abs(min(psfOrig(:)))/max(psfOrig(:));
    end

    % Normalize to unit volume.
    PSFOrig(:,:,ww) = psfOrig/sum(psfOrig(:));
end
fprintf('Maximum fractional negative PSF in original method: %f\n',maxFracNegative);

%% Check for agreement at each wavelength between new and old ways of getting PSF
%
% The mismatch is expressed as a fraction of the peak of the current PSF.
maxFracMismatch = 0;
maxMismatchWlIndex = 0;
fracMismatch = zeros(1,size(OTFMarimontWandell.OTF,3));
for ww = 1:size(OTFMarimontWandell.OTF,3)
    PSF1ISETEBioThisWl = PSFISETBio(:,:,ww);
    PSFOrigThisWl = PSFOrig(:,:,ww);
    fracMismatch(ww) = max(abs(PSFOrigThisWl(:)-PSF1ISETEBioThisWl(:)))/max(PSF1ISETEBioThisWl(:));
    if (fracMismatch(ww) > maxFracMismatch)
        maxFracMismatch = fracMismatch(ww);
        maxMismatchWlIndex = ww;
    end
    
    % Plot a slice through PSF
    figure; clf; hold on
    plot(PSF1ISETEBioThisWl(centerSample,:),'r','LineWidth',3);
    plot(PSFOrigThisWl(centerSample,:),'b','LineWidth',2);
    legend({'ISETBio PSF slice','Old method PSF slice'},'Location','NorthEast');
    xlabel('Position');
    ylabel('PSF');
    title(sprintf('Wavelength %d',OTFMarimontWandell.wave(ww)));
end
drawnow;
fprintf('Maximum fractional mismatch between current and original method: %f at wl index %d\n',maxFracMismatch,maxMismatchWlIndex);
[~,index] = sort(fracMismatch,'ascend');
for ww = 1:size(OTFMarimontWandell.OTF,3)
    figure(index(ww));
end
