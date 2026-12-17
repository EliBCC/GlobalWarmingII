# Global Warming II: Create Your Own Models in Python
This repo contains my submissions for the course "[Global Warming II: Create Your Own Models in Python](https://www.coursera.org/learn/global-warming-model)" found on Coursera. The course is offered by David Archer at the University of Chicago.

You can [view my course certificate here](https://coursera.org/share/5c87c722a81f86fc68c5b10a4763402d).

Note that the Python files are simplified scripts for the autograder. The Jupyter notebooks are intended to explain my process, so start there.

## [Naked Planet Model](naked_planet_model.ipynb)
An iterative simulation of the temperature of a planet over time. The simple model does not account for the atmosphere. I model the Earth, as well as experimenting with a very dry planet (Mars) and a planet with non-water oceans (Titan) to see how the model holds up.

| Planet | Modeled Temperature | Actual Temperature |
| --- | --- | --- |
| Earth | ~250K | 288K |
| Mars | ~220K | 208K |
| Titan (moon of Saturn) | ~85K | 94K |

Given the simplicity of the model, this is a good first approximation, and it is effective at modelling diverse planets.

## [Icesheet Model](icesheet_model.ipynb)
A 1-D model of the flow of ice on an ice sheet. Snow falls evenly across the sheet, and ice flows between cells based on the difference in elevation and the thickness of the ice. The model can be used to show the icesheet growing until it reaches equilibrium, or melting until it completely receeds.

![Ice sheet growing until it reaches equilibrium](images/icesheet_growing.gif)

## [Runaway Ice-Albedo Feedback Model](runaway_ice_model.ipynb)
Ice reflects sunlight, so a planet covered in ice stays cold, while a planet with little ice absorbs more sunlight and stays warm. This means that there can be multiple stable temperatures for the same amount of solar radiation. In this notebook I run the model through a cooling cycle and a warming cycle to show this hysteresis, including the sudden jump in temperature once the inflection point is reached. I also look at why the two cycles are not symmetrical.

![Incoming solar radiation vs temperature, showing the hysteresis between the cooling and warming cycles](images/runaway_ice_hysteresis.png)

## [Shallow Water Circulation](shallow-water_ciculation.ipynb)
A model of water flowing on a rotating planet. We start with a tower of water in the center of the grid, and watch how it spreads out under different conditions. Without rotation, the water sloshes back and forth and quickly settles. With rotation, the Coriolis effect turns the tower into a vortex, which prevents the tower of water from dissipating. When the rotation also changes with latitude, the whole structure moves west, like a Rossby wave.

I was curious why the vortex was weaker and moved more slowly on a larger grid, so the second half of the notebook investigates this. My first guess was that the change in rotation with latitude explained both. After analyzing the data, I found that the change in rotation with latitude does have a big impact on the speed of the wave, but the strength of the vortex depends more on how much space it has to spread out.

![Tower of water on a 3x3 grid spinning and moving west like a Rossby wave](images/rossby_wave_3x3.gif)

## [Forcings](forcings.ipynb)
A model of how the temperature changes with CO2 and with the particulate and SOx pollution that masks some of its effect. We compare "Business as Usual" with a "World Without Us", where humans disappear once CO2 reaches 400ppm. Perhaps surprisingly, the temperature rises immediately in a world without humans, since the masking effect goes away quickly while the CO2 remains.

![Transient temperature change for Business as Usual and World Without Us](images/forcings_transient.png)