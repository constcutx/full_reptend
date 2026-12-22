import sys
print("version:", sys.version)
try:
    import numpy
    print("numpy", numpy.__version__)
except Exception as e:
    print("numpy FAIL", e)
try:
    import matplotlib
    print("matplotlib", matplotlib.__version__)
except Exception as e:
    print("matplotlib FAIL", e)
try:
    from matplotlib import font_manager
    print("font:", font_manager.findfont("DejaVu Sans"))
except Exception as e:
    print("font FAIL", e)
