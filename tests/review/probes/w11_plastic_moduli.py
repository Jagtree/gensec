"""Plastic section moduli (geometry.properties, compute_plastic=True) against hand values.
Rectangle 300x500: Z_x = b h^2/4 = 1.8750e7 ; Z_y = h b^2/4 = 1.1250e7 mm3.
L of w06 (A = 90000): equal-area axis parallel to x: 300*y = 45000 -> y = 150 ;
   Z_x = 45000*75 (lower) + [300*50*25 + 100*300*200] (upper, lever arms from y = 150) = 3.375e6 + 0.375e6 + 6.0e6 = 9.7500e6
   equal-area axis parallel to y: left strip x<x0: 500*x0 = 45000 -> x0 = 90 ;
   Z_y = 45000*45 + [10*500*5 + 200*200*110] = 2.025e6 + 0.025e6 + 4.4e6 = 6.4500e6"""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
from shapely.geometry import Polygon, box
from gensec.geometry.properties import compute_section_properties
def Z(poly):
    p = compute_section_properties(poly, (), compute_plastic=True)
    return p.Z_x, p.Z_y
if __name__ == "__main__":
    print("rect:", Z(box(0, 0, 300, 500)), "hand (1.8750e7, 1.1250e7)")
    print("L   :", Z(Polygon([(0, 0), (300, 0), (300, 200), (100, 200), (100, 500), (0, 500)])), "hand (9.7500e6, 6.4500e6)")
