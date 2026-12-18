# Transducer

Return to [README](../README.md#simulation-settings-panels)

Return to [root](..)

![Screenshot of the transducer window](TransducerGUI.png)

The "Transducer" panel can be used to define the properties of the transducer. So far, the simulator proposes by the default the **Philips P4-1** phase array transducer, and the **Kolo L22-14v** linear array which have been calibrated using a needle hydrophone. Other transducers will be available in upcoming updates.


You may also choose to define a **Custom** transducer in the drop down panel. You will then have to fill in the specific properties of the transducer you want to simulate. Note that in that case, the phase response and impulse response will not be accurate but only estimates based on the bandwidth provided for the transducer.


Finally, if you have calibrated a transducer yourself that you wish to add, you can load your custom transmit and receive impulse responses using the buttons **Load transmit impulse response** and **Load receive impulse response**. (You first need to select **Load File** located in the drop-down menu under “impulse response” to activate the **Load** buttons.) The impulse response that you load (for both transmit and receive) must be stored in a mat file containing a variable **IR** (a vector, not a struct) with the impulse response sampled at a fixed sampling rate of 250 MHz (see `example_custom_data/custom_transmit_impulse_response.mat`). 


## Radiating surface and impulse response scale

PROTEUS radiates over the element area only, N·w·H in total (N elements of width w = **Element width** and height H), for linear and curved arrays alike. The geometry is defined once, in `GUIfunctions/get_element_geometry.m`, which returns two different ratios:

| Field | Definition | Meaning | P4-1 | C1-6D |
|---|---|---|---|---|
| `El.sourceScale` | w / span | **Modelling correction.** The fraction of the surface modelled for each element (its span) that radiates. PROTEUS scales the transmit source by it. | 1 | 0.950 |
| `El.fillFraction` | N·w / ((N−1)·p + w) | **Property of the transducer.** The fraction of the transducer face that radiates. | 0.832 | 0.950 |

* **Linear arrays** are modelled over the element width only, so the kerf is left out of the geometry: span = w and `sourceScale` = 1.
* **Curved arrays** are modelled without kerf: each element spans one pitch p along the arc. Only the fraction `sourceScale` = w/p radiates, so the source is scaled by it. The kerf itself is not resolved, because it is smaller than a grid cell and the lens changes the projected surface anyway.
* In both cases the radiating area is `fillFraction` of the face.

Impulse responses are defined **per element**:

* **Characterized transducers** (`Transducer-models/`): the characterization measures the pressure averaged over the whole face and divides it by `El.fillFraction`, i.e. the element impulse response is Pmean/(A·fillFraction). PROTEUS then needs no further correction. Do not also scale the source by `fillFraction`: that would count the kerf twice.
* **Estimated impulse responses** (from the bandwidth): a band-pass filter with unit gain. It sets the pulse shape only, not an absolute amplitude.
* In the default **Pressure** amplitude mode, the transmit pulse is scaled to the requested peak negative pressure **on the radiating element surface**, so the scale of the impulse response does not matter. It matters in **Voltage** mode and for the amplitude of the RF data.
* On receive, the RF signal is the mean pressure over the integration points of each element. For a curved array, these cover the whole pitch, kerf included.

The lens is modelled as a delay only (a cylindrical focus at the **Elevation focus**). A more realistic lens model is a known TODO.
