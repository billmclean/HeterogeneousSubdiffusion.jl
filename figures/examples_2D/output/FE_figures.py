# trace generated using paraview version 6.0.1
#import paraview
#paraview.compatibility.major = 6
#paraview.compatibility.minor = 0

#### import the simple module from the paraview
from paraview.simple import *
#### disable automatic camera reset on 'Show'
paraview.simple._DisableFirstRenderCameraReset()

# create a new 'XML Unstructured Grid Reader'
figure1_FE_0vtu = XMLUnstructuredGridReader(registrationName='figure1_FE_0.vtu*', FileName=['/home/bill/Projects/papers/HeterogeneousSubdiffusion.jl/figures/examples_2D/output/figure1_FE_0.vtu', '/home/bill/Projects/papers/HeterogeneousSubdiffusion.jl/figures/examples_2D/output/figure1_FE_1.vtu', '/home/bill/Projects/papers/HeterogeneousSubdiffusion.jl/figures/examples_2D/output/figure1_FE_2.vtu', '/home/bill/Projects/papers/HeterogeneousSubdiffusion.jl/figures/examples_2D/output/figure1_FE_3.vtu', '/home/bill/Projects/papers/HeterogeneousSubdiffusion.jl/figures/examples_2D/output/figure1_FE_4.vtu'])

# get animation scene
animationScene1 = GetAnimationScene()

# update animation scene based on data timesteps
animationScene1.UpdateAnimationUsingDataTimeSteps()

# Properties modified on figure1_FE_0vtu
figure1_FE_0vtu.TimeArray = 'None'

# get active view
renderView1 = GetActiveViewOrCreate('RenderView')

# show data in view
figure1_FE_0vtuDisplay = Show(figure1_FE_0vtu, renderView1, 'UnstructuredGridRepresentation')

# trace defaults for the display properties.
figure1_FE_0vtuDisplay.Representation = 'Surface'

# reset view to fit data
renderView1.ResetCamera(False, 0.9)

#changing interaction mode based on data extents
renderView1.Set(
    InteractionMode='2D',
    CameraPosition=[1.0, 1.0, 6.7],
    CameraFocalPoint=[1.0, 1.0, 0.0],
)

# update the view to ensure updated data information
renderView1.Update()

# set scalar coloring
ColorBy(figure1_FE_0vtuDisplay, ('POINTS', 'density'))

# rescale color and/or opacity maps used to include current data range
figure1_FE_0vtuDisplay.RescaleTransferFunctionToDataRange(True, False)

# show color bar/color legend
figure1_FE_0vtuDisplay.SetScalarBarVisibility(renderView1, True)

# get color transfer function/color map for 'density'
densityLUT = GetColorTransferFunction('density')

# get opacity transfer function/opacity map for 'density'
densityPWF = GetOpacityTransferFunction('density')

# get 2D transfer function for 'density'
densityTF2D = GetTransferFunction2D('density')

# Properties modified on renderView1
renderView1.OrientationAxesVisibility = 0

# Properties modified on renderView1.AxesGrid
renderView1.AxesGrid.Visibility = 1

# get layout
layout1 = GetLayout()

# layout/tab size in pixels
layout1.SetSize(1145, 962)

# current camera placement for renderView1
renderView1.Set(
    InteractionMode='2D',
    CameraPosition=[1.0, 1.0, 6.7],
    CameraFocalPoint=[1.0, 1.0, 0.0],
    CameraParallelScale=1.4142135623730951,
)

# save screenshot
SaveScreenshot(filename='/home/bill/Projects/papers/HeterogeneousSubdiffusion.jl/figures/examples_2D/output/figure1_FE_0.png', viewOrLayout=renderView1, location=16, ImageResolution=[1145, 962])

animationScene1.GoToNext()

# layout/tab size in pixels
layout1.SetSize(1145, 962)

# current camera placement for renderView1
renderView1.Set(
    InteractionMode='2D',
    CameraPosition=[1.0, 1.0, 6.7],
    CameraFocalPoint=[1.0, 1.0, 0.0],
    CameraParallelScale=1.4142135623730951,
)

# save screenshot
SaveScreenshot(filename='/home/bill/Projects/papers/HeterogeneousSubdiffusion.jl/figures/examples_2D/output/figure1_FE_1.png', viewOrLayout=renderView1, location=16, ImageResolution=[1145, 962])

animationScene1.GoToNext()

# layout/tab size in pixels
layout1.SetSize(1145, 962)

# current camera placement for renderView1
renderView1.Set(
    InteractionMode='2D',
    CameraPosition=[1.0, 1.0, 6.7],
    CameraFocalPoint=[1.0, 1.0, 0.0],
    CameraParallelScale=1.4142135623730951,
)

# save screenshot
SaveScreenshot(filename='/home/bill/Projects/papers/HeterogeneousSubdiffusion.jl/figures/examples_2D/output/figure1_FE_2.png', viewOrLayout=renderView1, location=16, ImageResolution=[1145, 962])

animationScene1.GoToNext()

# layout/tab size in pixels
layout1.SetSize(1145, 962)

# current camera placement for renderView1
renderView1.Set(
    InteractionMode='2D',
    CameraPosition=[1.0, 1.0, 6.7],
    CameraFocalPoint=[1.0, 1.0, 0.0],
    CameraParallelScale=1.4142135623730951,
)

# save screenshot
SaveScreenshot(filename='/home/bill/Projects/papers/HeterogeneousSubdiffusion.jl/figures/examples_2D/output/figure1_FE_3.png', viewOrLayout=renderView1, location=16, ImageResolution=[1145, 962])

animationScene1.GoToNext()

# layout/tab size in pixels
layout1.SetSize(1145, 962)

# current camera placement for renderView1
renderView1.Set(
    InteractionMode='2D',
    CameraPosition=[1.0, 1.0, 6.7],
    CameraFocalPoint=[1.0, 1.0, 0.0],
    CameraParallelScale=1.4142135623730951,
)

# save screenshot
SaveScreenshot(filename='/home/bill/Projects/papers/HeterogeneousSubdiffusion.jl/figures/examples_2D/output/figure1_FE_4.png', viewOrLayout=renderView1, location=16, ImageResolution=[1145, 962])

#================================================================
# addendum: following script captures some of the application
# state to faithfully reproduce the visualization during playback
#================================================================

#--------------------------------
# saving layout sizes for layouts

# layout/tab size in pixels
layout1.SetSize(1145, 962)

#-----------------------------------
# saving camera placements for views

# current camera placement for renderView1
renderView1.Set(
    InteractionMode='2D',
    CameraPosition=[1.0, 1.0, 6.7],
    CameraFocalPoint=[1.0, 1.0, 0.0],
    CameraParallelScale=1.4142135623730951,
)


##--------------------------------------------
## You may need to add some code at the end of this python script depending on your usage, eg:
#
## Render all views to see them appears
# RenderAllViews()
#
## Interact with the view, usefull when running from pvpython
# Interact()
#
## Save a screenshot of the active view
# SaveScreenshot("path/to/screenshot.png")
#
## Save a screenshot of a layout (multiple splitted view)
# SaveScreenshot("path/to/screenshot.png", GetLayout())
#
## Save all "Extractors" from the pipeline browser
# SaveExtracts()
#
## Save a animation of the current active view
# SaveAnimation()
#
## Please refer to the documentation of paraview.simple
## https://www.paraview.org/paraview-docs/nightly/python/
##--------------------------------------------