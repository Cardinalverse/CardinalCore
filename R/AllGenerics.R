
#### Spectral processing ####
## --------------------------
setGeneric("smoothSignal", 
	function(object, ...) standardGeneric("smoothSignal"))
setGeneric("reduceBaseline", 
	function(object, ...) standardGeneric("reduceBaseline"))

#### Peak processing ####
## -----------------------
setGeneric("peakPick", 
	function(object, ...) standardGeneric("peakPick"))
setGeneric("peakAlign", 
	function(object, ...) standardGeneric("peakAlign"))
setGeneric("peakGroup", 
	function(object, ...) standardGeneric("peakGroup"))
setGeneric("peakMerge", 
	function(object, ...) standardGeneric("peakMerge"))

