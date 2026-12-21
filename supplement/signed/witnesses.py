"""Check the two negative signed-walk witnesses by independent enumerations."""
from walks import brute_walk, walk, neighbors, need

def main():
    for k,expected in [(5,{0:2,1:0,2:0,3:-2,4:0,9:0,18:0}),
                       (6,{0:-4,1:-4,2:-4,3:-4,4:-2,9:-2,18:-2,35:-2})]:
        f=[(-1)**((x not in expected)+x.bit_count()) for x in range(1<<k)]
        adj=neighbors(f,k)
        for x,v in expected.items():
            need(brute_walk(adj,k,x)==walk(adj,k,x)==v, "signed witness")
        print("k",k,"component",expected,"sum",sum(expected.values()))
    print("PASS. Both methods give the stated signed counts.")

if __name__=="__main__":
    main()
