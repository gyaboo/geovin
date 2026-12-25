"""Draws the program icon: a pay interval between two shales, with a log curve. Needs Pillow."""
from PIL import Image, ImageDraw
import os
n = 1024; im = Image.new('RGBA', (n, n), (0, 0, 0, 0)); d = ImageDraw.Draw(im); m = Image.new('L', (n, n), 0)
ImageDraw.Draw(m).rounded_rectangle((0, 0, n - 1, n - 1), 170, fill=255)
b = Image.new('RGBA', (n, n), '#1d2b45'); d = ImageDraw.Draw(b); d.rectangle((0, 384, n, 640), fill='#1c9a1c')
d.line([(384, -40), (384, 256), (704, 448), (320, 640), (576, 832), (576, 1064)], fill='#ffd91a', width=112, joint='curve')
im.paste(b, (0, 0), m); im.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'openhole.ico'), sizes=[(s, s) for s in (16, 24, 32, 48, 64, 128, 256)])
