# FluorescentColonyImageAnalysis
I wrote this code to analyze paired brightfield and fluorescent images of a bacterial colony.
This was generated for a project headed by Courtney Price, PhD. The image dataset is not provided here. 

The code provided is intended to be used with a single pair of brightfield/fluorescent colony images. 
You will need to edit the code to input the paths of these images or to include it in a loop for multiple pairs. 

Input: A brightfield image (.tif) as image. A corresponding fluorescent image (.tif) as fluor_image
  * There should be a single, round colony in the center of the image without bubbles or reflections in the background.
  * The xy placement of the fluorescent must be the same as the brightfield image.
  * The images used here were 2400x3840 pixels at 8.0274um/pixel with ~0.5cm diameter colonies.
	
Output: A dataframe with details about the colony and fluorescence intensities, and a grayscale image with the colony contour drawn on it
