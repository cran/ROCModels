.onAttach <- function(libname, pkgname) {
  packageStartupMessage(
    "\nROCModels ", utils::packageVersion(pkgname), "\n",
    "Please cite ROCModels as:\n",
    "\n",
    "  Khan, R. A. and Ghebremichael, M. (2026). A critical review of ROC curve\n",
    "  estimation methods for biomedical research with open-source software.\n",
    "  Journal of Statistical Computation and Simulation, 1-37.\n",
    "  doi:10.1080/00949655.2026.2769109\n",
    "\n",
    "For the BibTeX entry, type citation(\"ROCModels\").\n"
  )
}