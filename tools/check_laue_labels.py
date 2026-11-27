# Author: Haixing Fang
# Email: haixingfang868@gmail.com
"""Exercise Laue label layout and uniform-marker ranking on a real Tk canvas."""
import os
import sys
import tkinter as tk
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from xdiffcalculator import app
from xdiffcalculator.snapshot import canvas_snapshot

root = tk.Tk()
root.attributes('-alpha', 0.0)
gui = app.Application(root)
root.geometry('1400x950')
settings = dict(app.DEFAULTS, beam_mode='Polychromatic (Laue)', mode='Single orientation', omega='13')
gui.show_result(app.calculate(settings))
gui.laue_labels.set(True)
root.update()
gui.draw()
texts = [gui.canvas.itemcget(item, 'text') for item in gui.canvas.find_withtag('laue_spot_label')]
assert len(texts) == 10
canvas_snapshot(gui.canvas, dpi=150).save(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'laue_labels_preview.png'))
gui.show_result(app.calculate(dict(settings, laue_weight='Uniform', colour='Energy')))
assert texts == [gui.canvas.itemcget(item, 'text') for item in gui.canvas.find_withtag('laue_spot_label')]
gui.zoom = 3.0
gui.draw()
assert len(gui.canvas.find_withtag('laue_spot_label')) <= 10
root.destroy()
print('Label layout, uniform ranking and zoom checks passed.')
