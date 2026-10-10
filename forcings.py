# This is a simple script for AI grader purposes
import numpy as np
import matplotlib.pyplot as plt
import math

# Setup constants
dT = 1                              # Years
date_range = [1900, 2100]           # Must include the years 2014 and 2015
preindustrial_CO2 = 280             # ppm
initial_CO2 = 290                   # ppm
growth_rate = 0.0225
drawdown_rate = 0.01
initial_radiative_forcing = -0.5    # W/m^2 
forcing_2xCO2 = 4                   # W/m^2/doubling
climate_sensitivity_2xCO2 = 3       # Degrees per doubling
rfScaled_2015 = -0.75               # W/m^2
t_response_time = 20

# Variables to store data
radiative_forcing = initial_radiative_forcing
years = np.arange(date_range[0], date_range[1] + dT, dT)
co2_business_as_usual = np.zeros_like(years, float)
co2_without_us = np.zeros_like(years, float)
temperature_eq_business_as_usual = np.zeros_like(years, float)
temperature_eq_without_us = np.zeros_like(years, float)
temperature_trans_business_as_usual = np.zeros_like(years, float)
temperature_trans_without_us = np.zeros_like(years, float)
rf_co2_bas = np.zeros_like(years, float)
rf_co2_wus = np.zeros_like(years, float)
year_temp_reaches_400 = 0

# Reusable reset function
def reset():
    global radiative_forcing, year_temp_reaches_400
    radiative_forcing = initial_radiative_forcing

    # Calculate the anthropogenic CO2 growth
    co2_business_as_usual[:] = (initial_CO2 - preindustrial_CO2) * np.power(1 + growth_rate * dT, (years - years[0]) / dT)
    # Add the preindustrial CO2
    co2_business_as_usual[:] += preindustrial_CO2

    # Now create the co2 model for World Without Us
    # Start by finding the index where CO2 exceeds 400
    index_co2_hits_400 = np.where(co2_business_as_usual > 400)
    if len(index_co2_hits_400) == 0:
        # If CO2 never exceeds 400, fail loudly
        raise IndexError("CO2 never exceeds 400ppm")
    index_co2_hits_400 = index_co2_hits_400[0][0]

    # Take the first part of the graph from co2_business_as_usual (including the first value where CO2 exceeds 400)
    co2_without_us[:index_co2_hits_400 + 1] = co2_business_as_usual[:index_co2_hits_400 + 1]

    # Calculate the rest of the values using a decaying exponential function
    co2_without_us[index_co2_hits_400:] = 340 + (co2_without_us[index_co2_hits_400] - 340) * np.power((1 - dT/100), years[index_co2_hits_400:] - years[index_co2_hits_400])

    # Set the year temperature reaches 400, for the rf masking cutoff 
    year_temp_reaches_400 = years[index_co2_hits_400]

    # Now reset temperatures
    temperature_eq_business_as_usual[:] = temperature_eq_without_us[:] =  0
    temperature_trans_business_as_usual[:] = temperature_trans_without_us[:] = 0
    rf_co2_bas[:] = rf_co2_wus[:] = 0

# Calculate radiative forcing of CO2 based on number of doublings (W/m^2 per doubling)
def radiativeForcingCO2(forcing_2xCO2, co2, preindustrial_CO2):
    return forcing_2xCO2 * math.log(co2 / preindustrial_CO2, 2)

"""
We are asked to fit the function 
`RF masking scaled = B * (pCO2 (year 2015) – pCO2 (year 2014))/( 1 year)`
to find that RF masking (2015) = -0.75 W/m^2
"""
def rfMaskingConst(co2_2015, co2_2014, rfScaled_2015):
    return rfScaled_2015 / (co2_2015 - co2_2014)

# Calculate masking due to sulfates. Assuming that sulfates are proportional to CO2 released up until 2015, and they don't hang around in the atmosphere
def rfMasking(rf_masking_const, co2_start, co2_end, dT, rfScaled_2015):
    unmasked = rf_masking_const * (co2_end - co2_start) / dT
    # We are holding the max masking to the value in 2015
    return max(unmasked, rfScaled_2015)

# Calculate the temperatures for each year
def calculateTemps(co2, t_eq, t_trans, rf_co2, rf_masking_const, rf_cutoff_year = np.inf):
    for i in range(len(years)):
        # Find forcing due to sulfates
        if i == 0:
            # Since RF Masking is computed from the difference in years, we cannot compute it for the first year
            rf_masking_w_per_m2 = 0
        elif years[i] >= rf_cutoff_year:
            # For the World Without Us scenario, we are told that sulfates disappear immediately after the cutoff year
            rf_masking_w_per_m2 = 0
        else:
            # Otherwise do the normal calculation
            rf_masking_w_per_m2 = rfMasking(rf_masking_const, co2[i-1], co2[i], dT, rfScaled_2015)

        # Find forcing due to CO2
        rf_co2_w_per_m2 = radiativeForcingCO2(forcing_2xCO2, co2[i], preindustrial_CO2)

        rf_co2[i] = rf_co2_w_per_m2

        # Sum the forcings
        rf_sum_w_per_m2 = rf_co2_w_per_m2 + rf_masking_w_per_m2

        # Calculate equilibrium temp (if CO2 stayed at this level for a long time, what would the temperature be?)
        t_eq[i] = rf_sum_w_per_m2 / forcing_2xCO2 * climate_sensitivity_2xCO2

        # In the first year, we can't calculate the change in transient temp because there's no comparison value
        if i == 0:
            continue
        # Calculate how much temperature change is actually achieved over this time period
        t_trans[i] = t_trans[i - 1] + (t_eq[i] - t_trans[i - 1]) / t_response_time * dT
reset()

# Instructions are to use the same masking const for both
index_2015 = np.where(years >= 2015)[0][0]
index_2014 = np.where(years >= 2014)[0][0]
rf_masking_const = rfMaskingConst(co2_business_as_usual[index_2015], co2_business_as_usual[index_2014], rfScaled_2015)

# Run simulations to calculate temperatures
calculateTemps(co2_business_as_usual, temperature_eq_business_as_usual, temperature_trans_business_as_usual, rf_masking_const)
calculateTemps(co2_without_us, temperature_eq_without_us, temperature_trans_without_us, rf_masking_const, year_temp_reaches_400)

# Plot equilibrium figures
plt.figure(figsize=(8,5))
plt.plot(years, temperature_eq_business_as_usual, label="Business as Usual")
plt.plot(years, temperature_eq_without_us, label="World Without Us")

plt.title("Temperature Change (equilibrium)")
plt.xlabel("Time (year)")
plt.ylabel("Temperature change (C)")
plt.grid(True, linestyle='--', alpha=0.6)
plt.legend()

plt.plot()

# Plot transient figures
plt.figure(figsize=(8,5))
plt.plot(years, temperature_trans_business_as_usual, label="Business as Usual")
plt.plot(years, temperature_trans_without_us, label="World Without Us")

plt.title("Temperature Change (transient)")
plt.xlabel("Time (year)")
plt.ylabel("Temperature change (C)")
plt.grid(True, linestyle='--', alpha=0.6)
plt.legend()

plt.plot()
