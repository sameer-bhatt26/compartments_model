# Compartments Model

This is the implementation of compartments drug release model, which 
takes into account the processes of drug diffusion and material surface erosion.
The model makes it possible to fit experimental data on the drug release and determine the drug diffusion coefficient and polymer erosion rate.

To run the calculations you should to:  
1. install python version > 3.0 (_for example, by official site https://www.python.org/downloads/_)
2. in the project folder install libraries with command on the command line:  
   `pip3 install -r requirements.txt`   
3. in the project folder run script with command  
   `python3 ./internal/model.py`  
   

Some help and instructions on how to use the model can be found on the `Manual` tab.  

Test experimental data are in the folder `./testfiles`.

## Initial drug amounts (PLA/betamethasone project)

The loading input is now **total initial drug per particle/fibre**, including
both free and bound drug. The second input is **initially bound drug as a
percentage of that total**, defaulting to 13.88% for this project's assumption.
This is editable and is not a universal binding fraction for other systems.

For total loading of 120 in the selected mass unit:

- Initial free drug: 103.344 (86.12%); this initializes the diffusion equations.
- Initial bound drug: 16.656 (13.88%); this is released through surface erosion.
- Their sum is 120, not 136.656.

Mass units are converted before splitting the total. Concentrations are uniform
initially; the amount in a shell equals its concentration times its volume.
The same allocation is used for slabs, cylinders, spheres, and size-distribution
calculations. Total loading must be positive and finite, and bound percentage
must be between 0 and 100. Set the percentage to 0 for all-free loading.

**Migration from upstream:** upstream initialized its diffusing pool from the
`mass` input and added `mass_bound` separately. To preserve those numerical
initial amounts, enter `old_mass + old_mass_bound` as the new total and
`100 * old_mass_bound / (old_mass + old_mass_bound)` as the bound percentage.
The former bound-mass input is now a percentage, not a mass.

This first change establishes initial amounts only. Reversible binding,
`k_on`/`k_off`, and fitting the new rate are not implemented yet.

Run the loading and solver regression checks from the repository root:

```sh
python -m unittest discover -s tests -v
```

