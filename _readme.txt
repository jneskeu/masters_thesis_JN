SIMULATION

The simulation setup is in its basic structure inspired by Fuhr et al (2024). In particular, this means that that the parallel processing setup with the (1:nsim){} loop and the structure of saving results in df$res is derived from their files. The DML functions are similar in their basic structure, in the sense that the splitting in a function and a subfunction is done similarly in the code of Fuhr. However, Fuhr used the DML1 learner, while this thesis relies on the DML2 learner with pooled residuals as derived in the DML section of the thesis.

To maintain a certain sense of order, the code is split in functions that refer to each other. The hierarchical order is the following, with indents showing reliance:

grid_simulation & baseline.R
	function_run_simulation
		DGP_1
		DGP_2
		DGP_3
		DML_Lasso
		DML_Ridge
		DML-LM
		DML-RF
		PDS

While the grid_simulation setup is pretty heavy as it is made for running self-contained on a more powerful machine, the baseline.R script is great for exploration (and has nothing in particular to do with the baseline despite the name). It calls the same functions as the grid runner script, which makes it more lightweight than if it would define everything on its own again. It was primarily used for testing DGPs, learner functions and everything else. It was also used for producing some supplementary analyses in the appendix that were not covered by the main simulation grid.


APPLICATION

One self-contained file. As sharing the SHARE dataset itself is, despite its name, a bit tricky, the script can load an already-filtered RDS file that is available in this repo (see line 20 in the application.R script for loading the RDS).