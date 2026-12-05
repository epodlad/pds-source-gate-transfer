"""Exploratory: verify the Fourier and Morlet transfer functions on known inputs."""
import exploratory_peak_test as test
import numpy as np
from scipy import fft


def main():
    n = test.N
    mask = np.ones(n, dtype=bool)
    mask[[72, 216]] = False
    projection = test.projection(mask, 1)
    kernels, masks = test.wavelet_kernels()
    wave_response = test.wavelet_fold(projection, kernels, masks)
    window = np.hanning(n+1)[:-1]
    fourier_rows = np.exp(-2j*np.pi*test.FIT[:, None]*np.arange(n)/n)*window
    fourier_response = test.folded_operator(fourier_rows@projection)*2/(test.FS*np.sum(window**2))
    shape = 1 + (test.KFREQ/15)**-2.7
    rng = np.random.default_rng(42)
    noise = rng.normal(size=(3000,test.LONG))
    noise = fft.irfft(fft.rfft(noise,axis=-1)*np.sqrt(shape),axis=-1)[:,:n]@projection.T
    f_ratio = test.periodogram(noise,window).mean(axis=0)/(fourier_response@shape)
    measured = [test.wavelet_power(noise[i:i+100],kernels,masks) for i in range(0,len(noise),100)]
    w_ratio = np.concatenate(measured).mean(axis=0)/(wave_response@shape)
    assert np.max(abs(f_ratio-1)) < .08 and np.max(abs(w_ratio-1)) < .04
    sine = np.cos(2*np.pi*np.arange(n)*41/n)[None,:]@projection.T
    f_best = test.FIT[np.argmax(test.periodogram(sine,window))]
    w_best = test.SCALES[np.argmax(test.wavelet_power(sine,kernels,masks))]
    assert f_best == 41 and w_best == 88
    print("Continuum mean/expected ranges", (f_ratio.min(),f_ratio.max()), (w_ratio.min(),w_ratio.max()))
    print("Recovered sinusoid [min], Fourier and Morlet", n*test.DT/f_best, w_best)


if __name__ == "__main__":
    main()
