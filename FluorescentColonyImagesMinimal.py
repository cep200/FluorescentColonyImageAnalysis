# -*- coding: utf-8 -*-
"""
Created on Thu Sep 12 11:45:38 2024
Last updated Tues Sept 2 2025

@author: Claudia Perez

Minimal code for running fluorescent colony image analysis on one pair of images.
You will need to update the image paths below. 

Input: A brightfield image (.tif) as image. A corresponding fluorescent image (.tif) as fluor_image
Output: A dataframe with details about the colony and fluoresence, and a grayscale image with the colony contour drawn on it
    
Important Notes: 
    1. There must be a single, round colony in the center of the image.
    2. No weird stuff in the image (bubbles in the agar, light reflections in the background, etc.)
        a. Some images may need to be cropped to remove abnormalities (crop the fluorescent image in the same way)
    3. The fluorecent image must be taken with the same exact XY-placement as the brightfield image 

"""

### Set these variables
# You may need to change \ to / for Windows paths
image_path = "./Images/image_BF.tif"
# Example: "C:/Users/.../2024-08-28-24h-Rep5.lif - 1_Glucose_BF.tif"
fluor_image_path = "./Images/image_YFP.tif"
# Example: "C:/Users/.../2024-08-28-24h-Rep5.lif - 1_Glucose_YFP.tif"
pixel_um = 8.0274 # change this to the µm size per pixel of your image; 8um/pixel
contour_area_lower_limit = 10000 # minimum area of a colony, in pixels (this aims for colonies with ~0.5cm diameter) (3840x2400 images)
roundness_lower_limit = 0.1 # lower limit of acceptable roundness of a colony contour (used to eliminate extraneous contours)

### Imports 
# This was run on Spyder 5.4.3 with Python 3.8.10 64-bit | Qt 5.15.2 | PyQt 5.15.9 | Windows 10
#pip install opencv-python
import cv2 # Version 4.7.0.72
import numpy as np # Version 1.25.0
import pandas as pd # Version 2.2.2
import imutils # Version 0.5.4
import os # os is a python built-in package
# for gini: a measure of pixel intensity distribution 
import photutils.morphology as pm # Version 1.13.0 / astropy Version 6.1.2

''' Functions
## get_contours(gray_image, contour_area_lower_limit=10000)
# return contours_list_sorted    
    # Takes in grayscale brightfield image, thresholds it, finds contours using cv2
    # Returns a list of contours from largest area to smallest
      
## get_colony_features(colony_contour, igy, igx)
# return roundness, colony_mask, center_pixel, colony_area, colony_perimeter
    # Takes in grayscale brightfield image and a contour from get_contours()
    # Returns contour features and a binary mask of the image with filled contour      
'''

### Functions ###############################################################
def get_contours(gray_image, contour_area_lower_limit=10000):
    '''
    Parameters
    ----------
    gray_image : grayscale brightfield image 
        Ex: brightfield.tif read in via cv2 and converted to grayscale with cv2
    contour_area_lower_limit : int, optional
        Number of pixels within a colony contour. The default is 10000.
        This number will depend on the size of the image and the size of the colony
        Default 10000 aims for a round colony of ~0.5cm diameter in a image of shape 2400x3840

    Returns
    -------
    contours_list_sorted : List
        List of cv2 contours sorted from largest area to smallest
        
    Description
    -------
    Takes in a greyscale brightfield image, thresholds the image and finds regions with high difference between neighboring pixels (contours)
    Sorts the contours based on size and excludes the contours smaller than contour_area_lower_limit
    Returns a list of contours sorted by largest area to smallest
        Presumably, the largest round contour in the image is the colony
    ''' 
    _, image_thresholded = cv2.threshold(gray_image, 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU)
    contours = cv2.findContours(image_thresholded, cv2.RETR_TREE, cv2.CHAIN_APPROX_SIMPLE)
    assert contours[1] is not None, 'Error: No contours found'
    contours = imutils.grab_contours(contours)
    list_of_contours = [c for c in contours if cv2.contourArea(c)>contour_area_lower_limit]
    
    contour_areas = [cv2.contourArea(c) for c in list_of_contours]
    sorted_contour_index = np.argsort(contour_areas)[::-1]
    contours_list_sorted = [list_of_contours[cn] for cn in sorted_contour_index]

    return contours_list_sorted     

def get_colony_features(colony_contour, igy, igx):
    '''    
    Parameters
    ----------
    colony_contour : Numpy contour object / Array of int32
        Contour that bounds the bacterial colony 
    igy : int
        y value of the shape of image_gray
    igx : int
        x value of the shape of image_gray

    Returns
    -------
    roundness : Float
        Between 0 and 1. 4pi*area/perimeter^2 
        A perfect circle will have roundness=1
    colony_mask : Array of uint8 the shape of image_gray
        Binary mask of the image with a blank background and filled colony contour
    center_pixel : Tuple
        The y and x coordinate values of the pixel at the center of the contour
        This comes from cv2.moments() 
    colony_area : Float
        Number of pixels within the colony contour
        This is a built-in feature of contours: cv2.contourArea()
    colony_perimeter : Float
        Number of pixels in the bound of the colony contour
        This is a built-in feature of contours: cv2.arcLength()
    '''   
    moments = cv2.moments(colony_contour)
    centroid_x = round(moments['m10']/moments['m00'])
    centroid_y = round(moments['m01']/moments['m00'])
    # contourArea may have problems if the contour overlaps itself
        # This shouldn't happen if the contour properly bounds a round colony
    colony_area = cv2.contourArea(colony_contour)
    colony_perimeter = cv2.arcLength(colony_contour, True)
    center_pixel = (int(centroid_y), int(centroid_x))
    roundness = 4*np.pi*(colony_area/(colony_perimeter**2))
    
    colony_mask = np.zeros((igy, igx))
    colony_mask = cv2.drawContours(colony_mask, [colony_contour], -1, (1, 1, 1), cv2.FILLED)
    colony_mask = colony_mask.astype(np.uint8)
 
    return roundness, colony_mask, center_pixel, colony_area, colony_perimeter

### End of Functions ########################################################

def main():
    # Output DataFrame Initialization 
    csv_frame = pd.DataFrame(columns=['filename', 'fluorescent colony average', 
                                      'number of pixels in colony', 
                                      'summed colony pixel intensity', 'gini',
                                      'MEC area', 'MEC radius', 'MEC radius mm',
                                      'fluorescent intensities for histogram', 
                                      'counts of fluorescent intensities for histogram'])
    # Brightfield image input
    assert os.path.exists(image_path), "Cannot access {}.".format(image_path)
    image = cv2.imread(image_path)
    image_gray = cv2.cvtColor(image, cv2.COLOR_BGR2GRAY)
    # Fluorescent image input
    assert os.path.exists(fluor_image_path), "Cannot access {}.".format(fluor_image_path)
    fluor_image = cv2.imread(fluor_image_path)
    fluor_gray = cv2.cvtColor(fluor_image, cv2.COLOR_BGR2GRAY)
    
    #image_gray.shape # 2400, 3840
    igx = image_gray.shape[1]
    igy = image_gray.shape[0]
    left_quad = int(igx/4) # 960   ##see new value below
    right_quad = igx-left_quad # 2880
    top_sixth = int(igy/6) # 400
    bottom_sixth = igy-top_sixth # 2000
    
    # Hardcoded for Courtney's dataset
    #left_quad = 880
    ##########
    
    # Colony selection by contour finding
    contours_list = get_contours(image_gray, contour_area_lower_limit)
    colony_contour = contours_list[0]
    roundness, colony_mask, colony_center, colony_area, colony_perimeter = get_colony_features(colony_contour, igy, igx)
    center_off = colony_center[0] <= top_sixth or colony_center[1] >= right_quad or colony_center[0] >= bottom_sixth or colony_center[1] <= left_quad
    #center_on = colony_center[0] >= top_sixth and colony_center[1] <= right_quad and colony_center[0] <= bottom_sixth and colony_center[1] >= left_quad
    
    '''
    It is possible (especially for small colonies) for the largest contour to be random in the background 
        The background contours tend to be very choppy and not round
    This while loop will go through the contours in contours_list until it finds one that is mostly round
        The roundness threshold allows for round colonies that are not perfect circles
            A perfect circle will have roundness of 1
            roundness = 4*pi*Area/perimeter^2   
    This while loop also selects for contours with the contour center within a certain bound based on image size
        The colony should be in the center of the image, so the colony/contour center should be nearly central
    '''
    which_contour = 0
    while which_contour < len(contours_list)-1 and (roundness < roundness_lower_limit or center_off):
    
        which_contour += 1
        colony_contour = contours_list[which_contour]
        roundness, colony_mask, colony_center, colony_area, colony_perimeter = get_colony_features(colony_contour, image_gray)
        center_off = colony_center[0] <= top_sixth or colony_center[1] >= right_quad or colony_center[0] >= bottom_sixth or colony_center[1] <= left_quad
        #center_on = colony_center[0] >= top_sixth and colony_center[1] <= right_quad and colony_center[0] <= bottom_sixth and colony_center[1] >= left_quad
    
    # Visualize the contour on the grayscale image
    image_contour = cv2.drawContours(image_gray.copy(), [colony_contour], -1, (255,0,0), thickness=10)
    image_contour = cv2.circle(image_contour, (colony_center[1], colony_center[0]), 30, (255,0,0), -1)
    
    # Minimum Enclosing Circle to bound the maximum colony size
    (xMEC, yMEC), MEC_radius = cv2.minEnclosingCircle(colony_contour)
    #MEC_center_pixel = (int(xMEC), int(yMEC))
        
    MEC_area = MEC_radius **2 * np.pi
    #MEC_perimeter = 2*np.pi*MEC_radius
    
    # Masks the colony contour onto the fluorescent image
    _, mask = cv2.threshold(colony_mask, 0, 255, cv2.THRESH_BINARY)
    #inverted_mask = cv2.bitwise_not(mask)
    fluor_masked = cv2.bitwise_and(fluor_gray, fluor_gray, mask=mask)
    #fluor_background_mask = cv2.bitwise_and(fluor_gray, fluor_gray, mask=inverted_mask)
    
    #fluor_background_pixels = np.where(fluor_background_mask > 0)
    #average_fluor_background = np.mean(fluor_background_mask[fluor_background_pixels])
    fluor_masked_pixels = np.where(fluor_masked > 0)
    fluor_intensities = fluor_masked[fluor_masked_pixels]
    average_fluor_colony = np.mean(fluor_intensities)
    sum_fluor_colony = np.sum(fluor_intensities)
    gini = pm.gini(fluor_intensities)
    unique_intensities, count_intensities = np.unique(fluor_intensities, return_counts=True)
            
    # Fills in the output dataframe
    csv_frame.at[0, 'filename'] = image_path
    csv_frame.at[0, 'fluorescent colony average'] = float(np.round(average_fluor_colony, 4))
    csv_frame.at[0, 'number of pixels in colony'] = int(np.round(colony_area))
    csv_frame.at[0, 'summed colony pixel intensity'] = int(np.round(sum_fluor_colony))
    csv_frame.at[0, 'gini'] = float(np.round(gini, 4))
    csv_frame.at[0, 'MEC area'] = float(np.round(MEC_area,4))
    csv_frame.at[0, 'MEC radius'] = float(np.round(MEC_radius,4))
    csv_frame.at[0, 'MEC radius mm'] = float(np.round(MEC_radius*(pixel_um/1000),4))
    csv_frame.at[0, 'fluorescent intensities for histogram'] = ' '.join(str(f) for f in list(unique_intensities))
    csv_frame.at[0, 'counts of fluorescent intensities for histogram'] = ' '.join(str(f) for f in list(count_intensities))
    
    return image_contour, csv_frame
    ############################# End ############################################
    
if __name__ == "__main__":
    output_image_contour, output_csv_frame = main()
