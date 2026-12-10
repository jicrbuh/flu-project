fetch 7KNA, async=0
hide everything, all
show cartoon, 7KNA
color white, 7KNA

# Selections include only above-threshold residues modeled in the validated chain mapping.
# Positions absent from the model remain listed in structural_drift.csv but are not selected.

select s201617, 7KNA and chain A and name CA and resi 13+15+29+30+45+46+53+55+57+61+64+67+78+79+80+81+84+90+96+99+104+106+107+117+130+131+137+138+139+139A+141+143+146+148+150+151+155+158+160+164+165+170+171+172+173+175+177+184+185+188+192+194+195+198+199+204+205+206+209+212+214+216+218+220+224+225+231+233+243+244+245+248+258+259+261+265+266+267+268+269+270+271+274+275+278+279+282+284+285+286+291+294+295+296+297+303+310+316+319+322+329+511+522+531+536+538+540+542+548+554+558+565+581+584+593+603+606+617+620+626+639+640+651+652+654+659
show spheres, s201617
color red, s201617
print('count_atoms s201617: %d' % cmd.count_atoms('s201617'))
# 2016_17: 126 mapped positions; 9 above-threshold positions absent

select s201718, 7KNA and chain A and name CA and resi 55+58+64+130+139+139A+146+151+165+169+170+192+194+195+198+225+232+233+244+259+268+269+285+290+306+316+522+538+584+617+626
show spheres, s201718
color blue, s201718
print('count_atoms s201718: %d' % cmd.count_atoms('s201718'))
# 2017_18: 31 mapped positions; 2 above-threshold positions absent

select s201819, 7KNA and chain A and name CA and resi 64+130+139+139A+146+151+165+169+170+182+194+195+196+198+224+225+233+244+259+268+269+280+282+285+304+316+522+538+584+617+626+644
show spheres, s201819
color green, s201819
print('count_atoms s201819: %d' % cmd.count_atoms('s201819'))
# 2018_19: 32 mapped positions; 4 above-threshold positions absent

select s201920, 7KNA and chain A and name CA and resi 29+64+130+139+139A+146+147+151+165+169+170+194+195+196+198+225+233+244+259+268+269+285+304+316+522+538+584+617+626
show spheres, s201920
color yellow, s201920
print('count_atoms s201920: %d' % cmd.count_atoms('s201920'))
# 2019_20: 29 mapped positions; 2 above-threshold positions absent

select s202021, 7KNA and chain A and name CA and resi 64+130+139A+146+151+164+165+170+195+196+225+233+259+268+269+285+316+321+522+538+584+617+626
show spheres, s202021
color magenta, s202021
print('count_atoms s202021: %d' % cmd.count_atoms('s202021'))
# 2020_21: 23 mapped positions; 3 above-threshold positions absent

select s202122, 7KNA and chain A and name CA and resi 64+123+130+139A+146+151+165+170+182+195+196+225+233+259+268+269+278+285+316+522+538+565+584+617+626
show spheres, s202122
color cyan, s202122
print('count_atoms s202122: %d' % cmd.count_atoms('s202122'))
# 2021_22: 25 mapped positions; 3 above-threshold positions absent

select s202223, 7KNA and chain A and name CA and resi 123+130+146+151+225+269+285+316+522+538+617+626
show spheres, s202223
color orange, s202223
print('count_atoms s202223: %d' % cmd.count_atoms('s202223'))
# 2022_23: 12 mapped positions; 1 above-threshold positions absent

select s202324, 7KNA and chain A and name CA and resi 55+57+106+123+130+146+151+178+225+269+285+310+522+538+593+617+626
show spheres, s202324
color purple, s202324
print('count_atoms s202324: %d' % cmd.count_atoms('s202324'))
# 2023_24: 17 mapped positions; 2 above-threshold positions absent

select s202425, 7KNA and chain A and name CA and resi 55+93+123+130+146+151+175+178+225+269+285+522+538+617+626
show spheres, s202425
color salmon, s202425
print('count_atoms s202425: %d' % cmd.count_atoms('s202425'))
# 2024_25: 15 mapped positions; 2 above-threshold positions absent

select s202526, 7KNA and chain A and name CA and resi 123+148+164+214+291+310
show spheres, s202526
color gray, s202526
print('count_atoms s202526: %d' % cmd.count_atoms('s202526'))
# 2025_26: 6 mapped positions; 0 above-threshold positions absent

set cartoon_transparency, 0.2
set sphere_scale, 0.6
dss
