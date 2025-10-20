import numpy as np
import iminuit as mn
import matplotlib.pyplot as plt
from scipy.special import erf
import pandas as pd
from numpy.fft import rfft, irfft
from scipy.stats import exponnorm
from scipy import odr

class fit:
    def __init__(self, xdata, ydata=None, xerr=None, yerr=None):
        # initialize with x and y data
        self.x = xdata
        if ydata is None:
            self.data=np.arange(len(xdata))
        else:
            self.data = ydata
        self.xerr = xerr
        self.yerr = yerr

    def auto_round(self, value, error):
        if error == 0:
            return value, error

        # Signifikante Stelle des Fehlers bestimmen
        exponent = int(np.floor(np.log10(abs(error))))
        first_digit = error / (10 ** exponent)

        # Entscheide: 1 oder 2 signifikante Stellen
        sig_digits = 2 if first_digit < 3 else 1

        # Anzahl Dezimalstellen berechnen
        decimal_places = sig_digits - exponent - 1

        # Fehler runden
        rounded_error = round(error, decimal_places)

        # Wert runden auf dieselbe Dezimalstelle
        rounded_value = round(value, decimal_places)

        return rounded_value, rounded_error



    def print_fit_report(self, fit_result, fit_errors, param_names, chi_squared=None):
        print("-"*50)
        print("Fit Results:")
        print("-"*50)
        print(f"95% confidence Interval")
        for i, name in enumerate(param_names):
            rounded_fit, rounded_error = self.auto_round(fit_result[i], 1.96*fit_errors[i])
            print(f"{name}: {rounded_fit} ± {rounded_error}")


        if chi_squared is not None:
            print(f"reduced chi²: {chi_squared}")
                
    def perform_fit(self, model, initial_guess, plot=False, report=False):
        # Create ODR model function (takes parameters as first argument)
        def odr_model(params, x):
            return model(x, *params)
        
        # Perform an ODR Fit to include errors in both x and y        
        odr_model_obj = odr.Model(odr_model)        
        # use initial guesses µ \pm 3σ to define the fit range
        fitmask= (np.abs(self.x - initial_guess[1]) < 3 * initial_guess[2])
        
        # Handle cases where errors are None
        x_errors = self.xerr[fitmask] if self.xerr is not None else None
        y_errors = self.yerr[fitmask] if self.yerr is not None else None
        
        data_obj = odr.RealData(self.x[fitmask], self.data[fitmask], sx=x_errors, sy=y_errors)        
        odr_obj = odr.ODR(data_obj, odr_model_obj, beta0=initial_guess)
        output = odr_obj.run()
        
        fit_result = output.beta
        fit_errors = output.sd_beta
        
        if plot:
            plotmask= (np.abs(self.x - fit_result[1]) < 3 * fit_result[2])  # µ ± 3σ interval for plotting (just the tip)
            # usually the fits are done iteratively -> multiple commands within a figure environment allow properly plotting the results
            plt.plot(self.x[plotmask], model(self.x[plotmask], *fit_result), label="Fit", color="red")
            plt.legend()
        
        if report:
            # Calculate reduced chi-squared from ODR output
            reduced_chi_sq = output.res_var if hasattr(output, 'res_var') else None
            self.print_fit_report(fit_result, fit_errors, [f"param_{i}" for i in range(len(fit_result))], reduced_chi_sq)
        
        return fit_result, fit_errors




class P5Kit:
    
    # inherit properties from fit class
    def __init__(self, xdata, ydata=None, xerr=None, yerr=None):
        self.fit_instance = fit(xdata, ydata, xerr, yerr)
        self.x = xdata
        self.data = ydata if ydata is not None else np.arange(len(xdata))
        self.xerr = xerr
        self.yerr = yerr
    
    def gaussian(self, x, A, mu, sigma, offset=0):
        """Gaussian function."""
        return A * np.exp(-0.5 * ((x - mu) / sigma) ** 2) + offset
    
    def FWHM_estimate(self, data):
        # make initial guess for the peak parameters
        half_max = np.max(data) / 2
        indices = np.where(data >= half_max)[0]
        if len(indices) < 2:
            raise ValueError("Not enough points to determine FWHM")
            return None
        
        fwhm = indices[-1] - indices[0]
        return fwhm/2.355  # Convert FWHM to sigma

    def FindNatriumPeaks(self, NoPeaks=2):
        # Perform a mere just-the tip fit 
        # determine µ of the peaks -> use properties of the Na lines (Documentation of the experiment)
        if NoPeaks==2:
            ratio=1275/511
            ElectronPeak=np.argmax(self.data)
            TransitionPeak=int(ElectronPeak*ratio)

            # estimate the noise amplitude of the data as this distorts estimates for the final sigma
            intermediate_sigma_electron=self.FWHM_estimate(self.data[ElectronPeak-100:ElectronPeak+100])
            intermediate_sigma_transition=self.FWHM_estimate(self.data[TransitionPeak-100:TransitionPeak+100])
            noise_interval=self.data[TransitionPeak-1*int(np.floor(intermediate_sigma_transition)):TransitionPeak+1*int(np.floor(intermediate_sigma_transition))]
            noise_level= np.abs((noise_interval[0]+  noise_interval[-1]))/2
            
            # final estimates for the sigmas
            sigma_electron=self.FWHM_estimate(self.data[ElectronPeak-100:ElectronPeak+100]-noise_level)
            sigma_transition=self.FWHM_estimate(self.data[TransitionPeak-100:TransitionPeak+100]-noise_level)
            return ElectronPeak, TransitionPeak, sigma_electron, sigma_transition
        
        else:
            # after cutting only the 511 keV peak remains within the spectrum -> finding a second one is impossible
            ElectronPeak=np.argmax(self.data)
            
            sigma_electron=self.FWHM_estimate(self.data[ElectronPeak-100:ElectronPeak+100])
            noise_interval=self.data[ElectronPeak-1*int(np.floor(sigma_electron)):ElectronPeak+1*int(np.floor(sigma_electron))]
            noise_level= np.abs((noise_interval[0]+  noise_interval[-1]))/2
            
            sigma_electron=self.FWHM_estimate(self.data[ElectronPeak-100:ElectronPeak+100]-noise_level)
            
            return ElectronPeak, None, sigma_electron, None
            
            
        
        







if __name__ == "__main__":
    data = np.array(pd.read_csv("Data/525_NuklElektronik/Spektrenmessungen/Natrium_Links1.txt", delimiter="\t")['Nummer'].values)
    x = np.arange(len(data))
    p5kit_instance = P5Kit(x, data,yerr=np.sqrt(data))


    ElectronPosition, TransitionPosition, SigmaElectron, SigmaTransition = p5kit_instance.FindNatriumPeaks(NoPeaks=2)
    
    
    # title will be omitted as this should be done in the caption either way
    plt.figure()
    plt.errorbar(x, data, yerr=np.sqrt(data), fmt='.', label='Data', color='lightgray', ecolor='lightgray', elinewidth=0.1, capsize=0.1, alpha=0.03)
    # perform the fit for both peaks within a 3 sigma interval around the peak positions
    initial_guess_electron = [data[ElectronPosition], ElectronPosition, SigmaElectron, 0]
    fit_result_electron, fit_errors_electron = p5kit_instance.fit_instance.perform_fit(
        p5kit_instance.gaussian,
        initial_guess_electron,
        plot=True,
        report=True
    )
    initial_guess_transition = [data[TransitionPosition], TransitionPosition, SigmaTransition, 0]
    fit_result_transition, fit_errors_transition = p5kit_instance.fit_instance.perform_fit(
        p5kit_instance.gaussian,
        initial_guess_transition,
        plot=True,
        report=True
    )
    plt.xlabel("Channel")
    plt.ylabel("Counts")
    plt.grid(True, which='both', linestyle='--', linewidth=0.5, alpha=0.7)    
    plt.legend()
    plt.show()

    