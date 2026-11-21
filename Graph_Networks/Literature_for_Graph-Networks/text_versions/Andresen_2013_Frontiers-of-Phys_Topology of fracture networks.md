## PHYSICS

# Topology of fracture networks



**[ORIGINAL RESEARCH ARTICLE](http://www.frontiersin.org/Physics/editorialboard)**
[published: 08 August 2013](http://www.frontiersin.org/Physics/editorialboard)
[doi: 10.3389/fphy.2013.00007](http://www.frontiersin.org/Physics/editorialboard)



_**[Christian André Andresen](http://community.frontiersin.org/people/ChristianAndresen/97182)**_ _**[1]**_ _**[, Alex Hansen](http://www.frontiersin.org/Community/WhosWhoActivity.aspx?sname=AlexHansen&UID=73058)**_ _**[1]**_ _**[*, Romain Le Goc](http://www.frontiersin.org/Community/WhosWhoActivity.aspx?sname=RomainLe_Goc&UID=97075)**_ _**[2]**_ _**[, Philippe Davy](http://www.frontiersin.org/Community/WhosWhoActivity.aspx?sname=PhilippeDavy&UID=96137)**_ _**[2]**_ _**and**_
_**[Sigmund Mongstad Hope](http://www.frontiersin.org/Community/WhosWhoActivity.aspx?sname=SigmundHope&UID=96132)**_ _**[1,3]**_


_1 Department of Physics, Norwegian University of Science and Technology, Trondheim, Norway_

_2 Geosciences Rennes (UPR 4661), Centre National de la Recherche Scientifique, Universite de Rennes 1, Rennes, France_

_3 Polytec Research Institute, Haugesund, Norway_



_**Edited by:**_
_Ferenc Kun, University of Debrecen,_
_Hungary_


_**Reviewed by:**_
_Jan Anders Åström, CSC - IT-center_
_for science, Finland_
_Zoltan Neda, Babes-Bolyai_
_University, Romania_


_***Correspondence:**_
_Alex Hansen, Department of_
_Physics, Norwegian University of_
_Science and Technology, N–7491_
_Trondheim, Norway_
_e-mail: alex.hansen@ntnu.no_



We propose a mapping from fracture systems consisting of intersecting fracture sheets
in three dimensions to an abstract network consisting of nodes and links. This makes it
possible to analyze fracture systems with the methods developed within modern network
theory. We test the mapping for two-dimensional geological fracture outcrops and find
that the equivalent networks are small-world and dissasortative. By analyzing the Discrete
Fracture Network model, which is used to generate artificial fracture outcrop networks,
we also find small world networks. However, the networks turn out to be assortative.


**Keywords: fractures, fracture networks, network topology, dual networks, network analysis**



**1. INTRODUCTION**
Topological analysis of networks has had an explosive growth
over the last decade (Barabási and Stanley, 2003). A large number of new concepts and quantitive tools for describing networks
have been introduced, making it possible to describe and classify
complex network structures at a level that never earlier has been
achieved (Albert and Barabási, 2002; Boccaletti et al., 2006). There
is one class, though, of networks that has resisted this kind of
analysis: Fracture networks. These consist of intersecting fracture
_sheets,_ making both the concepts of links and nodes far from obvious. Fracture networks, however, are extremely important from a
technological point of view. For example, in carbonate petroleum
reservoirs, the oil is transported through fracture networks as the
permeability of the porous matrix is too low (Van Golf-Racht
et al., 2007). Another example is the extraction of shale gas though
hydrofracturing (Mooney, 2011).
We propose a transformation from fracture network to an
equivalent network consisting of nodes and links. This makes
it possible to qualitatively and quantitatively characterize the
topology of fracture networks.
An important consequence of this is that it is possible to compare models that generate artificial networks with real networks
quantitatively.
Fracture _outcrop_ networks have been studied from a network
point of view by Valentini et al. (2007a,b). Fracture outcrops are
fracture lines visible on the surfaces of geological formations.
The outcrop fracture lines are one-dimensional cuts through
the two-dimensional fracture sheets. Valentini et al. treats fracture lines as links and their crossing points as nodes. This gives
a more narrow degree distribution than the transform proposed in this paper. However, Valentini et al. also conclude that
fracture networks are small-world networks (Valentini et al.,
2007a). In three dimensions where the fractures are sheets, the
transformation we propose is necessary to define the topology
network.



Our analysis is somewhat related to the information measure
for cities introduced by Rosvall et al. (2005).
We analyze in the following fracture data from eight outcrops found in south-east Sweden. A detailed description of the
bedrock composition and geological history are given in (Darcel
et al., 2006; Åström, 2007; Ström et al., 2008). We show one of
the outcrop fracture networks in **Figure 1A** . As we shall see, the
equivalent network (shown in **Figure 1B** ) constructed from the
original network has small-world character. Furthermore, it is
_disassortative._
We then go on to analyze artificial fracture networks generated with the Discrete Fracture Network (DFN) model (Darcel
et al., 2003). Examples of DFN generated fracture systems are
given in **Figure 2** . The equivalent networks constructed from the
original networks generated by this model also show small-world
behavior. However, they are _assortative._


**2. METHOD**
The eight outcrops covers between 250 and 600 m [2] . All visible
fractures with length over 0.5 m have been recorded in the data
sets. We prepare the data sets as follows. When tracing the fracture
lines, they may appear disconnected or doubled due to topography or ground weathering. An illustration of a outcrop is shown
in **Figure 3A** . We therefore use a reconnection procedure (Darcel
et al., 2009). That is, we first project fracture traces on a flat surface to reduce the perturbation due to rock surface topography.
Then scattered segments that are likely to belong to the same trace
are reconnected to one single segment accounting for orientation
and distance consistency. We focus on traces with a dashed-line,
disconnected step or layered patterns. We then straighten all the
fractures lines. The result is shown in **Figure 3B** .
We have now come to the central idea of this paper. In
**Figure 3C**, each fracture line has been associated with a node.
_Whenever two fracture lines cross, we place a link between the_
_nodes representing the two fracture lines._ In **Figure 3D**, we show



**[www.frontiersin.org](http://www.frontiersin.org)** [August 2013 | Volume 1 | Article 7 |](http://www.frontiersin.org/Interdisciplinary_Physics/archive) **1**


Andresen et al. Topology of fracture networks



























**FIGURE 1 | (A)** Fracture network of outcrop AMS000025 **(B)** Equivalent
network based on the original network shown in **(A)** .


**FIGURE 2 | Examples of fracture systmes generated with DFN model**
**for varying parameters α** _**l**_ **and** _**D**_ **2.**



**3. RESULTS**
Arguably the most central property of any complex network is the
degree distribution _P(k)_ . The degree, _k_, of a node is the number of
other nodes that it is linked to. The equivalent networks generated
from the outcrop networks show a broad degree distribution. We
plot the cumulative distribution, _P(> k)_ in **Figure 4** . When _P(k)_
follows a power-law the network is scale free (Albert and Barabási,
2002). We plot the data on a log-log scale and fit the average to
the power law _P(k)_ ∼ _k_ [−][2] _[.]_ [2] . The scaling ensues over one decade.
We note, however, as shown in the insert, that with such a short
range, an exponential fit would also match. In the case of the DFN
data the goodness of the power law fit is dependent on model
parameters.
The clustering is a local measure of how well a network is connected on a local neighbor-to-neighbor scale. The global clustering coefficient, _C_, is defined (Watts and Strogatz, 1998; Newman,
2003) as the average over all the local clustering coefficients, _Ci_,
for each node



_C_ = [1]

_N_



_i_ - = _N_



_Ci_ = [1]

_N_

_i_ = 1



_N_



_i_ - = _N_


_i_ = 1



2 _ENN, i_
(1)
_ki(ki_ - 1 _)_ _[,]_



the equivalent network consisting of nodes representing the fracture lines and links representing crossing fracture lines (Andresen,
2008).
We note that this equivalent network is as simple to construct
in a _three-dimensional system of fracture sheets:_ each fracture sheet
is represented by a node and whenever two sheets cross each other,
a link is placed between the equivalent nodes.



where _ki_ is the degree of node _i_, _N_ is the total number of nodes
and _ENN, i_ is the number of links between the nearest neighbors of
node _i_ . The clustering coefficient falls in the interval 0 ≤ _C_ ≤ 1,
and a high value indicates that there is a high chance that two
neighbors of a node is connected to each other. This makes the
network highly connected on a local scale, making it easy for
nodes to efficiently interact on this scale.
In order to determine whether the clustering coefficients found
for the networks are large for their number of nodes and links,
we compare them to rewired and random versions of the same
networks. In rewiring (Mathias and Gopal, 2001) two pairs of
connected nodes are selected at random, and the links interchanged so that two new pairs of connected nodes are created.
The procedure is repeated until all links are moved. This preserves the degree distribution since all nodes retain their initial
degree, but it removes any correlation between the degrees of the
connected nodes. For the random version all links are removed
and redistributed randomly between the nodes. This produces a
new degree distribution that is generally not broad. In all cases the



**[Frontiers in Physics](http://www.frontiersin.org/Interdisciplinary_Physics)** [| Interdisciplinary Physics](http://www.frontiersin.org/Interdisciplinary_Physics) [August 2013 | Volume 1 | Article 7 |](http://www.frontiersin.org/Interdisciplinary_Physics/archive) **2**


Andresen et al. Topology of fracture networks



quoted values for these networks are averaged over 1000 realizations. As can be seen from **Table 1**, the equivalent networks have
an average clustering coefficient of 0.18 which is more than an
order of magnitude larger than for comparable rewired networks,
and two orders of magnitude larger than for purely random
versions. Hence, they are well connected on a local scale.
The efficiency, _E_, is a global measure for how well the different parts of the network are connected, and how easily nodes
in different parts of the network can interact. The measure is
defined using the shortest distance, _dij_, between two nodes _i_ and _j_
(Boccaletti et al., 2006)



1
_E_ =
_N(N_  - 1 _)_




 

_(i, j)_ ∈ _N, i_ ̸= _j_



1
_,_ (2)
_dij_



and random versions means that compared to ordered networks
they have a large efficiency. We will discuss the impact of _C_ and _E_
for the equivalent networks in more detail below.
It is also interesting to study any correlations between the
degrees of linked nodes. Does high degree nodes link predominantly to low degree nodes or high degree nodes? (Maslov and
Sneppen, 2002) introduced a correlation matrix


_C(k_ 1 _, k_ 2 _)_ = _P_ _[P]_ _R_ _[(]_ _(_ _[k]_ _k_ [1] 1 _[,]_ _,_ _[ k]_ _k_ [2] 2 _[)]_ _)_ _[,]_ (3)


where _P(k_ 1 _, k_ 2 _)_ is the probability that a node of degree _k_ 1 is
linked to a node of degree _k_ 2 for the network to be investigated. _PR(k_ 1 _, k_ 2 _)_ is the same probability of a rewired version of
the network. If _C(k_ 1 _, k_ 2 _)_ = 1 for all _(k_ 1 _, k_ 2 _)_ then there is no
degree correlations in the linking between nodes. If _C(k_ 1 _, k_ 2 _) >_ 1
for some values of _(k_ 1 _, k_ 2 _)_ then there is an over-representation
of links between nodes of degree _k_ 1 and _k_ 2 in the investigated
network compared to that of a rewired version of the network.
If _C(k_ 1 _, k_ 2 _) <_ 1 there is an under-representation. Note that the
matrix _C(k_ 1 _, k_ 2 _)_ is symmetric.
In **Figure 5** we have plotted the average of the matrix _C(k_ 1 _, k_ 2 _)_
for all outcrops, where _PR(k_ 1 _, k_ 2 _)_ is averaged over 10000 realizations. We observe an over-representation of small degree nodes
linking to higher degree nodes, and an under-representation of
equal degree nodes linking to each other. Such networks are disassortative, and are abundant in naturally occurring networks
(Amaral et al., 2004; Hansen and Hansen, 2007).



where _dij_ = ∞ if node _i_ and _j_ are not connected. _E_ falls in the
interval 0 ≤ _E_ ≤ 1, and a high value indicates that it is easy for
nodes far apart in the network to interact since there on average
is just a few links between any two nodes.
In **Table 1** we present _E_ for all the equivalent networks and
their average is 0.065, which is smaller than for the rewired
( _ERW_ ) and random ( _ERA_ ) versions both having an average of 0.11.
However the efficiency ( _E_ ) is only smaller by a factor of about 2,
making _E_ and _ERW/RA_ of the same order. We would expect the
rewired and random networks to have a high efficiency, several
orders of magnitude larger than ordered networks, because they
have a large portion of long-range links. The fact that the equivalent networks have an efficiency comparable to that of the rewired



**Table 1 | List of the number of nodes (fractures), links, maximum degree** _**k**_ **max, average degree** _**k**_ **[¯]** **, clustering coefficient** _**C**_ **, clustering coefficient**

**for rewired networks** _**CRW**_ **, clustering coefficient for random networks** _**CRA**_ **, efficiency** _**E**_ **, efficiency for rewired networks** _**ERW**_ **, and efficiency for**

**random networks** _**ERA**_ **for all the outcrop samples.**


**Sample** **Nodes** **Links** _**k**_ **max** _**k**_ ¯ _**C**_ _**C**_ _**RW**_ _**C**_ _**RA**_ _**E**_ _**E**_ _**RW**_ _**E**_ _**RA**_


AMS000025 787 858 23 2.18 0.170 0.0048 0.00178 0.046 0.104 0.101


AMS000026 716 520 20 1.45 0.088 0.0033 0.00087 0.019 0.048 0.032


AMS000205 973 1188 32 2.44 0.193 0.0043 0.00174 0.032 0.122 0.118


AMS000206 737 487 11 1.32 0.120 0.0013 0.00067 0.004 0.033 0.020


AMS000208 955 1297 31 2.72 0.226 0.0067 0.00213 0.079 0.138 0.138


AMS000209 955 1162 27 2.43 0.177 0.0050 0.00178 0.068 0.119 0.118


AMS100234 946 1549 44 3.27 0.236 0.0138 0.00291 0.133 0.164 0.172


AMS100235 785 1392 44 3.55 0.243 0.0180 0.00394 0.141 0.176 0.192


Average 857 1057 29 2.42 0.182 0.0072 0.00198 0.065 0.113 0.111


**Table 2 | List of degree distribution power-law exponents α** _**k**_ **, clustering coefficient C, clustering coefficient for rewired networks** _**CRW**_ **,**

**clustering coefficient for comparable random networks** _**CRA**_ **, efficiency E, efficiency for rewired networks** _**ERW**_ **, and efficiency for comparable**

**random networks** _**ERA**_ **for various fracture length power-law exponents α** _**l**_ **.**


**αl** **αk** _**C**_ _**C**_ _**RW**_ _**C**_ _**RA**_ _**E**_ _**E**_ _**RW**_ _**E**_ _**RA**_


2.00 2.2 0.08 0.019 0.047 0.028 0.042 0.11


2.25 1.7 0.11 0.013 0.031 0.027 0.049 0.11


2.50 1.4 0.17 0.013 0.019 0.037 0.083 0.10


2.75 1.2 0.26 0.014 0.014 0.050 0.134 0.09

3.00 0.9/1.3 [1] 0.31 0.013 0.008 0.050 0.154 0.07


**[www.frontiersin.org](http://www.frontiersin.org)** [August 2013 | Volume 1 | Article 7 |](http://www.frontiersin.org/Interdisciplinary_Physics/archive) **3**


Andresen et al. Topology of fracture networks



The characteristic path length, _L_ is defined as the average
distance between any pair of nodes of a network,



by _Pi_ 1 _Pi_ 2 · · · _Pin_ giving the probability that a fracture line midpoint is placed in that subsquare. By tuning the probabilitites _Pi_,
the desired fractal dimension _D_ 2 is set, see (Davy et al., 2010) for
details.
The results of analyzing the equivalent networks of the DFN
model networks are given in **Table 2** . The data are based on 1000
networks of comparable size to those in the outcrop fracture data
sets. From the table, we see the same trends as those observed in
**Table 1** for the eight Outcrop fracture data sets and it is possible to find a combination of α _l_ and _D_ 2 to make match between
them. However, we show in **Figure 6** the averaged degree correlation matrix. This indicates an _assortative_ network structure:
nodes of equal coordination number tend to be connected. This
is the opposite of what is observed for the outcrop data sets, see
**Figure 5** . Hence, the topology of the artificial networks is quite
different from the natural ones. This implies that the topology


1A kink in the slope around _k_ = 60 gives 0.9 when fitting for smaller values of
_k_ and 1.3 for larger values.



1
_L_ =
_N(N_  - 1 _)_




 
_dij._ (4)
_(i, j)_ ∈ _N, i_ ̸= _j_



Having a large clustering coefficient indicates a large local connectivity, and a small characteristic path length indicates a large
global connectivity. When both of these criteria are fulfilled, we
have a small-world network (Watts and Strogatz, 1998). Networks
consisting of more than one disjoint part will have _dij_ = ∞
for at least one pair of nodes. Hence, the characteristic path
length is not a good measure for the global connectivity of
such networks. However a small value of _dij_ for most pairs of
nodes will give a large average value for 1 _/dij_ which is measured by the efficiency. Therefore a large _E_ is comparable to a
small _L_ for describing the global connectedness. Since the fracture networks found in the outcrops have been shown to have
a clustering coefficient significantly larger than rewired and random versions, and an efficiency of the same order as the rewired
and random networks we conclude that these are small-world
networks.
We now turn to analyzing the DFN model (Darcel et al., 2003).
It is based on the observation that the length of fracture lines in
outcrops, _l_, are distributed according to a power law (Renshaw,
1999; Bonnet et al., 2001)


_p(l)_ ∼ _l_ [−][α] _[l]_ _,_ (5)


with α _l_ typically in the range 1.7–3.2 (Bonnet et al., 2001).
The outcrops can be divided into two groups: one with α _l_ = 3
(ASM000205 and ASM000206) and one with α _l_ = 2 _._ 3 ± 0 _._ 2 (the
rest) (Davy et al., 2010). The angular distribution of the directions of the fractures depends on stress history of the fracture
system. We assume here the simplest, i.e., a uniform distribution.
(Åström, 2007) has measured the angle distribution for some of
the data sets we consider here. They are not uniformly distributed.
However, there are clear correlations between fracture length and
direction in the data sets. This is not captured by a single angle
distribution function. Introducing a non-uniform angle distribution in the DFN model does not have a significant impact.
Lastly, the position of the fractures must be specified. The DFN
model uses a hierarchical construction (Schertzer and Lovejoy,
1987; Meakin, 1991) to place the midpoints of the fractures on
a fractal set characterized by a fractal dimension _D_ 2. _D_ 2 lies for
natural fracture in the range 1.5 to 2.0 (Bonnet et al., 2001). The
outcrop data has _D_ 2 ≈ 2 Åström (2007). In order to generate
the fractal set on which the midpoints of the fracture lines are
placed, one uses the hierarchical algorithm described by Schertzer
and Lovejoy (1987) and (Meakin, 1991): Starting with a square,
this is divided into _l_ [2] subsections. Each subsection is assigned a
probability _Pi_ (i.e. a number between 0 and 1) where _i_ runs from
1 to _l_ [2] . This procedure is then repeated for each subsection, which
is divided into _l_ [2] sub-subsections, and new probabilities _Pi_ are
assigned to each sub-subsection. Repeating this procedure _n_ times
splits the original square into _l_ [2] _[n]_ subsquares, each chracterized

























**[Frontiers in Physics](http://www.frontiersin.org/Interdisciplinary_Physics)** [| Interdisciplinary Physics](http://www.frontiersin.org/Interdisciplinary_Physics) [August 2013 | Volume 1 | Article 7 |](http://www.frontiersin.org/Interdisciplinary_Physics/archive) **4**


Andresen et al. Topology of fracture networks



of the fracture network themselves, artificial and real, are
quite different. This difference is not visible from direct
observation.
In the study by Åström (2007), the outcrop data set is compared with models based on the physical process behind the
network. The analysis is performed not on the dual network, but
on the fracture network directly. Åström concludes that there are
significant discrepancies between the models and the data. These
discrepancies are geometrical rather than topological in contrast
to the present analysis.
Hence, by constructing the equivalent networks, we have
access to the entire analysis toolbox of modern network theory for fracture networks. As we have shown in the analysis



presented, this makes it possible to test fracture network
models on a quantitative level beyond what has been possible
earlier.


**ACKNOWLEDGMENT**
We thank Svensk Kärnbränslehantering AB for outcrop data and
H. F. Hansen and E. Skjetne for discussions. Christian André
Andresen and Alex Hansen thank Statoil and The Norwegian
Academy of Science and Letters for funding through their VISTA
program. Sigmund Mongstad Hope and Alex Hansen thank the
Norwegian Research Council for funding through the CLIMIT
program, grant no. 199970. We also thank the referees for having
improved our paper considerably.



**REFERENCES**
Albert, R., and Barabási, A. L. (2002).
Statistical mechanics of complex
networks. _Rev. Mod. Phys._ 74:47.
doi: 10.1103/RevModPhys.74.47
Amaral, L. A. N., Barrat, A., Barabasi,
A. L., Caldarelli, G., De Los Rios,
P., Erzan, A., et al. (2004). Virtual
Round Table on ten leading
questions for network research.
_Eur. Phys. J. B_ 38, 143–145. doi:
10.1140/epjb/e2004-00109-x
Andresen, C. A. (2008). _Properties_
_of Fracture Networks and Other_
_Network_ _Systems_ . Ph.D. thesis,
NTNU, Trondheim.
Åström, J. A. (2007). Statistical analysis
of shear cracks on rock surfaces. _Eur._
_Phys. J. B_ 56, 291–295. doi: 10.1140/
epjb/e2007-00138-y
Barabási, A. L. (2003). _Linked_ . New
York, NY: Plume.
Boccaletti, S., Latora, V., Moreno,
Y., Chavez M., and Hwang, D. U.
(2006). Complex networks: structure and dynamics. _Phys. Rep._ 424,
175–308. doi: 10.1016/j.physrep.
2005.10.009
Bonnet, E., Bour, O., Odling, N. E.,
and Davy, P. (2001). Scaling of fracture systems in geological data. _Rev._
_Geophys._ 39, 347–383. doi: 10.1029/
1999RG000074
Darcel, C., Bour, O., Davy P., and de
Dreuzy, J. R. (2003). Connectivity
properties of two-dimensional fracture networks with stochastic fractal
correlation. _Water Res._ 39:1272. doi:
10.1029/2002WR001628
Darcel, C., Davy, P., Bour O., and
de Dreuzy, J. R. (2006). Discrete



fracture network for the forsmark
site. _Swed. Nucl. Fuel Waste Manage._
R-06-79.
Darcel, C., Davy, P., Le Goc, R.,
de Dreuzy, J. R., and Bour, O.
(2009). Statistical methodology for
discrete fracture model-including
fracture size, orientation uncertainty together with intensity uncertainty and variability. _Swed. Nucl._
_Fuel Waste Manage._ R-09-38.
Davy, P., Le Goc, R., Darcel, C., Bour,
O., de Dreuzy, J. R., and Munier,
R. (2010). A likely universal model
of fracture scaling and its consequence for crustal hydromechanics.
_J. Geophys. Res._ 115:B10411. doi:
10.1029/2009JB007043
Hansen, H. F., and Hansen, A. (2007).
A monte carlo model for networks
between professionals and society.
_Phys. A_ 377, 698–708. doi: 10.1016/
j.physa.2006.11.064
Maslov, S., and Sneppen, K. (2002).
Specificity and stability in topology of protein networks. _Science_
296, 910–913. doi: 10.1126/science.
1065103
Mathias, N., and Gopal, V. (2001).
Small worlds: how and why. _Phys._
_Rev. E_ 63:021117. doi: 10.1103/
PhysRevE.63.021117
Meakin, P. (1991). Invasion percolation on substrates with
correlated disorder. _Phys. A_ 173,
305–324. doi: 10.1016/0378-4371
(91)90366-K
Mooney, C. (2011). The truth about
fracking. _Sci. Am._ 305, 80–85.
Newman, M. E. J. (2003). The structure and function of complex



networks. _SIAM Rev._ 45, 167–256.
doi: 10.1137/S003614450342480
Renshaw, C. E. (1999). Connectivity
of joint networks with power law
length distributions. _Water_ _Res._
_Res._ 35, 2661–2670. doi: 10.1029/
1999WR900170
Rosvall, M., Trusina, A., Minnhagen
P., and Sneppen, K. (2005).
Networks and cities: an information perspective. _Phys. Rev. Lett._
94:028701. doi: 10.1103/PhysRev
Lett.94.028701
Schertzer, D., and Lovejoy, S. (1987).
Physical modeling and analysis of
rain and clouds by anisotropic
scaling multiplicative processes. _J._
_Geophys. Res._ 92, 9693–9714. doi:
10.1029/JD092iD08p09693
Ström, A., Andersson, J., Skagius,
K., and Winberg, A. (2008). Site
descriptive modelling during
characterization for a geological repository for nuclear waste
in sweden. _Appl._ _Geochem._
23, 1747–1760. doi: 10.1016/
j.apgeochem.2008.02.014
Valentini, L., Perugini, D., and
Poli, G. (2007a). The “SmallWorld” topology of rock
fracture networks. _Phys. A_ 377,
323–328. doi: 10.1016/j.physa.2006.
11.025
Valentini, L., Perugini, D., and Poli, G.
(2007b). The “Small-World” nature
of fracture/conduit networks: possible implications for disequilibrium
transport of magmas beneath midocean ridges. _J. Volcanol. Geotech._
_Res._ 159, 355–365. doi: 10.1038/
30918



Van Golf-Racht, T. D. (2007).
Naturally-fractured carbonate
reservoirs. _Dev. Petr. Sci._ 44, 683.
Watts, D. J., and Strogatz, S. H.
(1998). Collective dynamics of
‘Small-World’ networks. _Nature_
393, 440–442. doi: 10.1038/30918


**Conflict of Interest Statement:** The
authors declare that the research
was conducted in the absence of any
commercial or financial relationships
that could be construed as a potential
conflict of interest.


_Received: 28 May 2013; paper pending_
_published: 07 June 2013; accepted: 30_
_July 2013; published online: 08 August_
_2013._
_Citation:_ _Andresen_ _CA,_ _Hansen_ _A,_
_Le Goc R, Davy P and Hope SM_
_(2013) Topology of fracture networks._
_Front. Physics_ _**1**_ _[:7. doi: 10.3389/fphy.](http://dx.doi.org/10.3389/fphy.2013.00007)_
_[2013.00007](http://dx.doi.org/10.3389/fphy.2013.00007)_
_This article was submitted to Frontiers_
_in Interdisciplinary Physics, a specialty of_
_Frontiers in Physics._
_Copyright © 2013 Andresen, Hansen,_
_Le Goc, Davy and Hope. This is an open-_
_access article distributed under the terms_
_[of the Creative Commons Attribution](http://creativecommons.org/licenses/by/3.0/)_
_[License (CC BY). The use, distribution or](http://creativecommons.org/licenses/by/3.0/)_
_reproduction in other forums is permit-_
_ted, provided the original author(s) or_
_licensor are credited and that the origi-_
_nal publication in this journal is cited, in_
_accordance with accepted academic prac-_
_tice. No use, distribution or reproduction_
_is permitted which does not comply with_
_these terms._



**[www.frontiersin.org](http://www.frontiersin.org)** [August 2013 | Volume 1 | Article 7 |](http://www.frontiersin.org/Interdisciplinary_Physics/archive) **5**




---
**⚠ Equation warning**: Mathematical notation was detected on pages [2, 3, 4]. These equations may be garbled or incomplete in this text version. Refer to the original PDF for those pages.
---
