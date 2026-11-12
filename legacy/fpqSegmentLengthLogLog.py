#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Jul 31 14:12:03 2020

fpqSegmentLengthLogLog.py

log-log plot of segment lengths, from an input file of x,y nodes 

input:
    name of ascii text file of x,y nodes 
    
options:
    -Bn, number of bins  

@author: davidhealy
"""

import fracpaq as fpq 
import matplotlib.pylab as plt 
import sys 
import numpy as np 

#   defaults 
CM2INCHES = 0.3937 
bGrid = True 
nBins = 20  
xSize = 15.0 * CM2INCHES 
ySize = 15.0 * CM2INCHES   

#   process command line arguments; filename is mandatory 
bFilename = True 
for sArg in sys.argv[1:]:   
    #   input data file 
    if "-I" in sArg:
        fn = sArg[2:]
        bFilename = True 
    #   number of bins 
    if "-B" in sArg:
        nBins = int(sArg[2:])
        
#   filename is mandatory         
if not bFilename:
    sys.exit('Usage: python3 fpqSegmentLengthLogLog.py -I<inputfilename>')

#   get nodes and lengths 
nodelist = fpq.getNodes(fn='Tullo2.txt')
xnodelist = nodelist[0] 
ynodelist = nodelist[1]
seglengths = fpq.getSegLengths(xnodelist, ynodelist)
nTraces = len(seglengths)
incSegLength = (max(seglengths)-min(seglengths))/nBins
segBins = np.arange(min(seglengths), 
                      max(seglengths)+2*incSegLength, 
                      incSegLength)
nlog, binlog = plt.histogram(seglengths, bins=segBins)

print("Minimum segment length:", np.min(seglengths))
print("Histogram counts:", nlog)
print("Cumulative sum:", np.cumsum(nlog))


#   plot the segment length distribution 
fig, ax = plt.subplots(figsize=(xSize,ySize))
plt.loglog(binlog[0:-1], nlog, 'o', markersize=6, markeredgecolor='k')
plt.xlabel('Trace length [km]')
plt.ylabel('Count')
plt.xlim(min(seglengths)*.95, max(seglengths)*1.05)
plt.grid(True, which='both')
ax.set_axisbelow(True)
plt.title('Segment length distribution, n=%i' % nTraces)
plt.savefig("fpqSegmentLengthLogLogDensity_Faults_Tulu_Moye_Large_5KM.png", dpi=300)
plt.show()


# Filter out segment lengths that are less than or equal to 0.1
filtered_lengths = [x for x in seglengths if x > 0.1]
print("Filtered lengths:", filtered_lengths)

# Use filtered_lengths for the histogram
segBins = np.arange(min(filtered_lengths), 
                      max(filtered_lengths) + 2 * incSegLength, 
                      1)
nlog, binlog = plt.histogram(filtered_lengths, bins=segBins)
cumsum = np.cumsum(nlog)

# Debug statements
print("Histogram counts:", nlog)
print("Cumulative sum:", cumsum)

print("Min of filtered_lengths:", min(filtered_lengths))
print("Max of filtered_lengths:", max(filtered_lengths))
print("incSegLength:", incSegLength)

# Manually set the bin edges
bin_edges = np.linspace(min(filtered_lengths), max(filtered_lengths), num=nBins+1)

# Use filtered_lengths for the histogram
nlog, binlog = np.histogram(filtered_lengths, bins=bin_edges)
cumsum = np.cumsum(nlog)

# Filter out zero counts
filtered_binlog = binlog[:-1][nlog > 0]
filtered_cumsum = cumsum[nlog > 0]

# Plot the cumulative segment length distribution
fig, ax = plt.subplots(figsize=(xSize, ySize))
plt.loglog(filtered_binlog, max(cumsum) - filtered_cumsum, 'o', markersize=6, markeredgecolor='k')
plt.xlabel('Trace length [km]')
plt.ylabel('Count')
plt.xlim(min(filtered_lengths), max(filtered_lengths) * 1.05)
plt.grid(True, which='both')
ax.set_axisbelow(True)
plt.title('Segment length cumulative distribution, n=%i' % nTraces)
plt.savefig("fpqSegmentLengthLogLogCumulative_Faults_Tulu_Moye_Large_5KM.png", dpi=300)
plt.show()
print('Plotted %5d segments & lengths' % nTraces)
