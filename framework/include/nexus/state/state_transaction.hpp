#pragma once
#include <functional>
#include <memory>
#include <string>
#include <vector>
#include <stdexcept>
#include <iostream>
namespace Nexus {
// A restore point remains alive through every participant's commit. Destruction
// releases it only; restoring is an explicit operation, never a member commit.
class StateSnapshot {
public:
    virtual ~StateSnapshot()=default;
    virtual void restore()=0;
    virtual void release() noexcept {}
};
class FunctionStateSnapshot final:public StateSnapshot {
public:
    explicit FunctionStateSnapshot(std::function<void()> restore):restore_(std::move(restore)){}
    void restore()override{restore_();}
private:std::function<void()> restore_;
};
inline std::unique_ptr<StateSnapshot> stateSnapshot(std::function<void()> restore) {
    return std::make_unique<FunctionStateSnapshot>(std::move(restore));
}
class StateTransaction final:public StateSnapshot {
public:
    explicit StateTransaction(bool auto_restore=false):auto_restore_(auto_restore){}
    ~StateTransaction(){if(auto_restore_&&active_)try{restore();}catch(const std::exception& e){std::cerr<<"[Error] transaction recovery failed: "<<e.what()<<std::endl;}}
    void add(std::string name,std::unique_ptr<StateSnapshot> snapshot){if(snapshot)entries_.push_back({std::move(name),std::move(snapshot)});}
    void release() noexcept override {active_=false;for(auto& e:entries_)e.second->release();entries_.clear();}
    void restore()override {
        if(!active_)return;
        std::string failures;
        for(auto it=entries_.rbegin();it!=entries_.rend();++it)try{it->second->restore();}catch(const std::exception& e){failures+=it->first+": "+e.what()+"; ";}catch(...){failures+=it->first+": unknown recovery failure; ";}
        active_=false;
        if(!failures.empty())throw std::runtime_error("Transaction rollback incomplete: "+failures);
    }
private:bool active_=true,auto_restore_=false;std::vector<std::pair<std::string,std::unique_ptr<StateSnapshot>>> entries_;
};
inline std::string memberIdentity(const std::string& name) {
    static const char* hex="0123456789ABCDEF";std::string out;
    for(unsigned char c:name)if((c>='a'&&c<='z')||(c>='A'&&c<='Z')||(c>='0'&&c<='9')||c=='_'||c=='-')out+=c;
    else {out+='%';out+=hex[c>>4];out+=hex[c&15];}
    return out;
}
}
