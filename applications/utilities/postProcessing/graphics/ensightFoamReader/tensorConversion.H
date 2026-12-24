if (component == 0)
{
    var_array[counter++] = passiveValue(tf[n].xx());
}
else if (component == 1)
{
    var_array[counter++] = passiveValue(tf[n].yy());
}
else if (component == 2)
{
    var_array[counter++] = passiveValue(tf[n].zz());
}
else if (component == 3)
{
    var_array[counter++] = passiveValue(tf[n].xy());
}
else if (component == 4)
{
    var_array[counter++] = passiveValue(tf[n].xz());
}
else if (component == 5)
{
    var_array[counter++] = passiveValue(tf[n].yz());
}
else if (component == 6)
{
    var_array[counter++] = passiveValue(tf[n].yx());
}
else if (component == 7)
{
    var_array[counter++] = passiveValue(tf[n].zx());
}
else if (component == 8)
{
    var_array[counter++] = passiveValue(tf[n].zy());
}
