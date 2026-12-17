"""Run explicit user-supplied educational manifests; no eval of text operations."""
from __future__ import annotations
import argparse, ast, collections, copy, json, math, pathlib, runpy, sys
from decimal import Decimal

ALLOWED_IMPORTS={"__future__","math","typing","fractions","random","decimal","struct","collections","statistics"}
BLOCKED_NAMES={"eval","exec","compile","open","__import__","input","getattr","setattr","delattr","globals","locals","breakpoint","exit","quit"}
SAFE_EXCEPTIONS={"ValueError","TypeError","IndexError","KeyError","ZeroDivisionError","OverflowError","ArithmeticError"}
class Unsupported(Exception): pass

def load_module(path):
    src=path.read_text(encoding="utf-8")
    tree=ast.parse(src,filename=str(path))
    for node in ast.walk(tree):
        if isinstance(node,ast.Import):
            assert all(a.name.split(".")[0] in ALLOWED_IMPORTS for a in node.names)
        elif isinstance(node,ast.ImportFrom):
            assert node.level==0 and node.module.split(".")[0] in ALLOWED_IMPORTS
        elif isinstance(node,ast.Call) and isinstance(node.func,ast.Name):
            assert node.func.id not in BLOCKED_NAMES
        elif isinstance(node,ast.Attribute) and node.attr.startswith("__"):
            assert node.attr in {"__init__","__len__","__iter__","__repr__","__name__"}
    return runpy.run_path(str(path),run_name="mission07_example")

def equal(actual, expected, rel, absolute, loc="result"):
    if isinstance(expected,dict):
        if not isinstance(actual,dict): raise AssertionError(f"{loc}: expected mapping, got {type(actual).__name__}")
        for k,v in expected.items():
            if k not in actual: raise AssertionError(f"{loc}: missing field {k}")
            equal(actual[k],v,rel,absolute,loc+"."+k)
    elif isinstance(expected,list):
        if not isinstance(actual,(tuple,list)) or len(actual)!=len(expected): raise AssertionError(f"{loc}: sequence mismatch (got {repr(actual)[:180]}, expected {repr(expected)[:180]})")
        for i,(a,e) in enumerate(zip(actual,expected)): equal(a,e,rel,absolute,f"{loc}[{i}]")
    elif isinstance(expected,bool):
        if actual is not expected: raise AssertionError(f"{loc}: {actual!r} != {expected!r}")
    elif isinstance(expected,int):
        if isinstance(actual,bool) or not isinstance(actual,(int,float)) or actual!=expected:
            raise AssertionError(f"{loc}: {actual!r} != {expected!r}")
    elif isinstance(expected,float):
        if isinstance(actual,bool) or not isinstance(actual,(int,float)) or not math.isclose(actual,expected,rel_tol=rel,abs_tol=absolute):
            raise AssertionError(f"{loc}: {actual!r} != {expected!r} (rel={rel}, abs={absolute})")
    elif actual != expected: raise AssertionError(f"{loc}: {actual!r} != {expected!r}")

def tolerances(domain,slug,manifest,c):
    p=manifest.get("tolerance_policy",{})
    if domain=="computer-science": return (0,1e-12 if slug=="complexity" else 0)
    if domain=="chemistry":
        # Per-file documented values; use most specific fields for other cases.
        if slug=="periodic-trends": return (1e-12,1e-10 if c.get("function")=="slater_zeff_outermost" else 1e-12)
        if slug=="chemical-bonding": return (1e-12,1e-10 if c.get("function")=="vsepr_geometry" else 1e-12)
        return (1e-12,1e-12)
    return (c.get("rel_tol",p.get("rtol",p.get("default_rel_tol",1e-12))),c.get("abs_tol",p.get("atol",p.get("default_abs_tol",1e-12))))

def basic(domain,slug,m,manifest,c,cases):
    name=c["function"]; inputs=copy.deepcopy(c.get("inputs",c.get("input")))
    if not isinstance(inputs,dict): raise Unsupported("non-mapping inputs")
    if "same_as" in inputs: inputs=copy.deepcopy(cases[inputs["same_as"]]["inputs"])
    if c.get("special_float") or c["id"] in {"rep-38","rep-39","cs_invalid_nan_length","C01-T10","C03-T10","T06_I5_infinite_value","T01_I5_nan_input"}:
        def decode(value):
            if isinstance(value,str) and value.lower() in {"nan","inf","infinity","-infinity","-inf"}:return float(value)
            if isinstance(value,list):return [decode(v) for v in value]
            if isinstance(value,dict):return {k:decode(v) for k,v in value.items()}
            return value
        inputs=decode(inputs)
    if c["id"]=="C02-T06":
        return [m["classify_igneous_silica"](sio2_wt_pct=x) for x in inputs["sequence_sio2_wt_pct"]]
    if c["id"]=="T06_N4_r2_equals_pearson_squared":
        r2=m["pearson_correlation"](**inputs)**2
        equal(r2,m["simple_linear_regression"](**inputs)["r2"],1e-12,1e-12)
        return r2
    if c["id"]=="T03_N3_deterministic_srs_seed":
        a=m["simple_random_sample"](**inputs); b=m["simple_random_sample"](**inputs)
        assert a==b and len(a)==inputs["n"] and len(set(a))==len(a)
        return "identical_across_repeated_calls_with_seed_7"
    if c["id"]=="T03_N4_srs_with_replacement_n_gt_N":
        a=m["simple_random_sample"](**inputs)
        assert len(a)==8 and all(v in inputs["population"] for v in a)
        return "length_equals_8"
    if c["id"]=="T05_N3_one_tailed_equals_half_two_tailed":
        one=m["one_sample_t_test"](**inputs)["p_value"]
        two=m["one_sample_t_test"](**{**inputs,"alternative":"two-sided"})["p_value"]
        equal(one,two/2,1e-9,1e-12)
        return one
    base,*fields=name.split(".")
    if ("synthetic_linear_series" in inputs and slug=="weather-climate"):
        assert inputs.pop("synthetic_linear_series")=="14.0 + 0.02*i for i in range(40)"
        inputs["temperatures_c"]=[14.0+0.02*i for i in range(40)]
    expr=c.get("expression")
    if expr=="moment_magnitude(m0_b) - moment_magnitude(m0_a)":
        return m[base](inputs["m0_b"])-m[base](inputs["m0_a"])
    result=m[base](**inputs)
    if expr=="result * 365.25": result*=365.25
    elif expr=="N(t) + (N0 - N(t))": result=result+(inputs["n0"]-result)
    elif expr: raise Unsupported("unknown expression")
    for field in fields: result=result[field]
    target=c.get("target_field")
    if target=="sum(layer.volume_fraction)":
        result=sum(x["volume_fraction"] for x in result["layers"])
    elif target=="all_residuals":
        result={k:result[k] for k in c["expected"]}
    elif target: result=result[target]
    if "expected_indices" in c:
        return {k:result[int(k)] for k in c["expected_indices"]}
    if "expected_gcd" in c:return result["gcd"]
    return result

def cs_rep(m,c):
    x=c["inputs"]
    if c["id"]=="rep-20":return [m["full_adder"](*v) for v in x["all_8_combinations"]]
    if c["id"]=="rep-40":
        a,b,t=x["a"],x["b"],x["target"]
        return {"exact_float_eq":a+b==t,"isclose_within_tol":math.isclose(a+b,t,rel_tol=1e-12,abs_tol=0),"decimal_delta_positive":Decimal.from_float(a+b)-Decimal.from_float(t)>0}
    if c["id"]=="rep-43":
        assert x["range_integers"]=="0..63"
        return {"all_match_mod_3":all(m["dfa_binary_divisible_by_3"](bin(i)[2:])["accepted"]==(i%3==0) for i in range(64))}
    raise Unsupported("unknown representation adapter")

def cs_complex(m,c):
    x=c["inputs"]
    if c["id"]=="cmp-22":
        data=list(range(x["n"]))
        return {"quadratic":m["has_duplicate_quadratic_O1_space"](data),"hashset":m["has_duplicate_hashset_On_space"](data)}
    if c["id"]=="cmp-23":
        return {"quadratic_found":m["has_duplicate_quadratic_O1_space"](x["arr"])[0],"hashset_found":m["has_duplicate_hashset_On_space"](x["arr"])[0]}
    raise Unsupported("unknown complexity adapter")

def cs_linear(m,c):
    # Explicit, finite translations of prose operation cases (no eval).
    n=int(c["id"].split("-")[1]); T=m[c["target"]]
    if n==1:
        a=T(3,0); a.set(1,99); return [a.to_list(),a.get(1)]
    if n==2:return T(0).to_list()
    if n==3:return T(2).get(2)
    if n==4:return T(-1)
    if n in (5,6):
        a=T(1)
        for i in range(16 if n==5 else 1000):a.append(i)
        return {"size":len(a),"capacity":a.capacity,"resizes":a.resize_count,"total_writes":a.total_writes}
    if n==7:
        a=T();a.append(10);a.append(30);a.insert(1,20);a.insert(0,5);v=a.pop(2);return [a.to_list(),v]
    if n==8:return T().pop()
    if n==9:
        a=T();a.append(2);a.prepend(1);a.append(2);a.append(3);r=a.delete_first(2);s=a.delete_first(99);v=a.pop_front();return [a.to_list(),r,s,v,a.get(1)]
    if n==10:return T().pop_front()
    if n==11:
        a=T();a.append(7);r=a.delete_first(7);return [r,a.to_list()]
    if n==12:
        a=T();a.append("b");a.prepend("a");a.append("c");x=a.pop_back();i=a.check_invariants();y=a.pop_front();j=a.check_invariants();z=a.pop_back();k=a.check_invariants();return [x,y,z,i,j,k]
    if n==13:return T().pop_back()
    if n==14:
        a=T()
        for v in (10,20,30):a.push(v)
        return [a.peek(),a.pop(),a.pop(),a.pop(),a.is_empty()]
    if n==15:return T().pop()
    if n==16:
        a=T(3)
        for v in (1,2,3):a.enqueue(v)
        result=[a.dequeue(),a.dequeue()]
        for v in (4,5,6):a.enqueue(v)
        while not a.is_empty():result.append(a.dequeue())
        return result
    if n==17:return T().dequeue()
    if n==18:
        a=T();a.append_right(2);a.append_left(1);a.append_right(3);a.append_left(0);l=a.to_list();x=a.pop_left();y=a.pop_right();return [l,x,y,a.to_list()]
    raise Unsupported("unknown linear case")

def cs_graph(m,c):
    n=int(c["id"].split("-")[1])
    if n<=12:
        kind=c["graph"]; G=m["GraphAdjacencyList"]; g=G(directed=kind in ("weighted_task_dag","directed_3_cycle_PQR"))
        if kind=="campus_undirected": edges=[("A","B"),("A","C"),("B","D"),("B","E"),("C","F"),("E","F")]
        elif kind=="island_network": edges=[("I1","I2"),("I2","I3"),("I4","I5")];g.add_vertex("I6")
        elif kind=="weighted_task_dag":edges=[("A","B"),("A","C"),("B","D"),("C","D")]
        elif kind=="directed_3_cycle_PQR":edges=[("P","Q"),("Q","R"),("R","P")]
        else:raise Unsupported("unknown graph")
        for u,v in edges:g.add_edge(u,v)
        if n in (1,6):
            x=g.bfs(c["start"]);return {"order":x[0],"distances":x[1],"reachable":sorted(x[0])} if not isinstance(x,dict) else {**x,"reachable":sorted(x["order"])}
        if n==2:
            return g.dfs_iterative(c["start"])
        if n in (3,7,8,10):return g.has_cycle()
        if n==4:
            x=g.to_adjacency_matrix(); matrix=x[1] if isinstance(x,tuple) else x
            return all(matrix[i][j]==matrix[j][i] for i in range(len(matrix)) for j in range(len(matrix)))
        if n in (5,9):return g.connected_components()
        if n==11:return g.bfs("Z")
        if n==12:return g.add_vertex("")
    if n<=18:
        a=m["BinarySearchTree"]()
        for x in c["inputs"] if isinstance(c["inputs"],list) else [4,2,6,1,3,5,7]:a.insert(x)
        if n==13:return {"preorder":a.preorder(),"inorder":a.inorder(),"postorder":a.postorder(),"height":a.height(),"depth_3":a.depth(3),"invariant":a.verify_bst_invariant()}
        if n==14:return {"inserted":a.insert(4),"size":len(a)}
        if n==15:return {"height":a.height(),"inorder":a.inorder(),"invariant":a.verify_bst_invariant()}
        if n==16:return {"height":a.height(),"inorder":a.inorder(),"contains_5":a.contains(5)}
        if n==17:return {"height":a.height(),"depth_42":a.depth(42),"preorder":a.preorder()}
        if n==18:return a.depth(99)
    a=m["BinaryMinHeap"](c["inputs"])
    if n==20:return a.pop()
    if n==22:return {"peek_before":a.peek(),"popped":a.pop(),"peek_after":a.peek()}
    return [a.pop() for _ in range(len(a))]

def cs_sort(m,manifest,c):
    n=int(c["id"].split("-")[1])
    def sort(name,data,**kwargs):
        if name=="quicksort_med3":name="quicksort";kwargs["pivot_strategy"]="median_of_three"
        if name=="quicksort_last":name="quicksort";kwargs["pivot_strategy"]="last"
        return m[name](data,**kwargs)
    if n==9:
        for function in c["functions"]:
            for dataset in c["datasets"]:
                data=manifest["datasets"][dataset];out,_=sort(function,list(data))
                assert out==sorted(data) and m["is_non_decreasing"](out) and collections.Counter(out)==collections.Counter(data)
        return True
    if n==10:
        for fn in c["functions"]:
            out,_=sort(fn,copy.deepcopy(c["inputs"]),key=lambda x:x[0]);equal(out,c["expected"],0,0)
        return c["expected"]
    if n in (11,12):
        out,_=sort(c["function"],copy.deepcopy(c["inputs"]),key=lambda x:x[0])
        return out if n==11 else out!=sorted(c["inputs"],key=lambda x:x[0])
    if n in (13,14,15):return sort(c["function"],list(c["inputs"]))[1]
    if n==16:return sort("quicksort",list(c["inputs"]["items"]),pivot_strategy=c["inputs"]["pivot_strategy"])[1]["comparisons"]
    if n in (19,20): return m["comparison_sort_lower_bound"](**c["inputs"])["exact_ceil_log2_n_fact"]
    raise Unsupported("unknown sorting case")

def run_one(domain,slug,m,manifest,c,cases):
    if domain=="computer-science":
        cid=c["id"]
        if slug=="linear":return cs_linear(m,c)
        if slug=="trees-graphs":return cs_graph(m,c)
        if slug=="representation" and cid in {"rep-20","rep-40","rep-43"}:return cs_rep(m,c)
        if slug=="complexity" and cid in {"cmp-22","cmp-23"}:return cs_complex(m,c)
        if slug=="search-sort" and cid not in {"ss-01","ss-02","ss-03","ss-04","ss-05","ss-06","ss-07","ss-08","ss-17","ss-18"}:return cs_sort(m,manifest,c)
    return basic(domain,slug,m,manifest,c,cases)

def run_domain(root):
    domain=json.loads(next(root.glob("concepts/*/concept.json")).read_text())["domain"]
    result=[]
    for f in sorted(root.glob("concepts/*/test_cases.json")):
        slug=f.parent.name; m=load_module(f.with_name("examples.py")); manifest=json.loads(f.read_text()); cases=manifest.get("cases",manifest.get("test_cases")); lookup={c["id"]:c for c in cases}; assert len(lookup)==len(cases)
        for c in cases:
            expected_exc=c.get("expected_exception"); expected=c.get("expected",c.get("expected_indices",c.get("expected_gcd",c.get("expected_stats",c.get("expected_comparisons",c.get("expected_ceil_log2_n_fact",c.get("expected_stable_violated")))))))
            if domain=="computer-science" and slug=="search-sort" and c["id"]=="ss-09":expected=True
            rel,absolute=tolerances(domain,slug,manifest,c)
            try:
                if expected_exc and expected_exc not in SAFE_EXCEPTIONS:raise Unsupported("unsupported exception")
                try:actual=run_one(domain,slug,m,manifest,c,lookup)
                except Unsupported:raise
                except Exception as e:
                    if expected_exc and type(e).__name__==expected_exc:pass
                    else:raise AssertionError(f"unexpected {type(e).__name__}: {str(e)[:180]}") from e
                else:
                    if expected_exc:raise AssertionError(f"expected {expected_exc}, no exception raised")
                    equal(actual,expected,rel,absolute)
                result.append({"concept":slug,"id":c["id"],"status":"pass"})
            except Unsupported as e:result.append({"concept":slug,"id":c["id"],"status":"skip","message":str(e)})
            except Exception as e:result.append({"concept":slug,"id":c["id"],"status":"fail","message":str(e)})
    return result

if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument("root",type=pathlib.Path);parser.add_argument("--output",type=pathlib.Path);args=parser.parse_args()
    res=run_domain(args.root)
    summary=dict(collections.Counter(x["status"] for x in res))
    print(json.dumps({"domain":args.root.resolve().name,"summary":summary,"issues":[x for x in res if x["status"]!="pass"]},indent=2))
    if args.output:args.output.write_text(json.dumps(res,indent=2)+"\n")
    sys.exit(bool(summary.get("fail") or summary.get("skip")))
