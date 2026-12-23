#pragma once

#include <array>
#include <cerrno>
#include <cstring>
#include <filesystem>
#include <fcntl.h>
#include <poll.h>
#include <signal.h>
#include <spawn.h>
#include <stdexcept>
#include <stop_token>
#include <string>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>
#include <zlib.h>

namespace krinon::star2711b {

// One process per input, with a literal filename argument and no shell.
// Ordinary gzip streams are read by zlib without launching a child.
class Lines {
    using Path=std::filesystem::path;
    using Command=std::vector<std::string>;
public:
    static bool native(const Command& cmd) {
        return cmd.empty() || cmd==Command{"cat"} || cmd==Command{"zcat"} ||
               cmd==Command{"gzip","-dc"} || cmd==Command{"gzip","-cd"} ||
               cmd==Command{"gunzip","-c"};
    }

private:
    std::array<char,262144> buffer_;
    std::size_t begin_=0,end_=0;
    gzFile gzip_=nullptr;
    pid_t child_=-1;
    int pipe_=-1;
    Path name_;
    std::stop_token stop_;
    void reap(bool cancel) {
        if (pipe_!=-1) { ::close(pipe_); pipe_=-1; }
        if (child_<=0) return;
        if (cancel) ::kill(child_,SIGKILL);
        int status=0;
        pid_t rc;
        do { rc=::waitpid(child_,&status,0); } while (rc<0 && errno==EINTR);
        child_=-1;
        if (!cancel && (rc<0 || !WIFEXITED(status) || WEXITSTATUS(status)!=0))
            throw std::runtime_error("readFilesCommand failed for "+name_.string());
    }
    bool refill() {
        if (stop_.stop_requested()) return false;
        begin_=end_=0;
        if (gzip_) {
            const int n=gzread(gzip_,buffer_.data(),buffer_.size());
            int status;
            gzerror(gzip_,&status);
            if (n<0 || (status!=Z_OK && status!=Z_STREAM_END))
                throw std::runtime_error("invalid or truncated gzip stream: "+name_.string());
            end_=n;
        } else if (pipe_>=0) {
            struct pollfd fd{pipe_,POLLIN,0};
            while (!stop_.stop_requested()) {
                const int ready=::poll(&fd,1,100);
                if (!ready || (ready<0 && errno==EINTR)) continue;
                if (ready<0) throw std::runtime_error("cannot wait for input");
                const auto n=::read(pipe_,buffer_.data(),buffer_.size());
                if (n<0 && errno==EINTR) continue;
                if (n<0) throw std::runtime_error("cannot read input");
                if (!n) reap(false);
                end_=n;
                break;
            }
        }
        return end_!=0;
    }
public:
    Lines(const Path& path,const Command& command,std::stop_token stop):name_(path),stop_(stop) {
        if (native(command)) {
            if (path=="-" || path=="/dev/stdin") {
                const int fd=::dup(STDIN_FILENO);
                if (fd>=0) {
                    gzip_=gzdopen(fd,"rb");
                    if (!gzip_) ::close(fd);
                }
            } else gzip_=gzopen(path.c_str(),"rb");
            if (!gzip_) throw std::runtime_error("cannot open input "+name_.string());
            gzbuffer(gzip_,262144);
            return;
        }
        auto words=command;
        words.push_back(path.string());
        std::vector<char*> argv;
        for (auto& word : words) argv.push_back(word.data());
        argv.push_back(nullptr);
        int fds[2];
        if (::pipe2(fds,O_CLOEXEC)!=0) throw std::runtime_error("cannot create readFilesCommand pipe");
        posix_spawn_file_actions_t actions;
        int error=posix_spawn_file_actions_init(&actions);
        if (!error) {
            error=posix_spawn_file_actions_adddup2(&actions,fds[1],STDOUT_FILENO);
            if (!error) error=posix_spawnp(&child_,argv[0],&actions,nullptr,argv.data(),environ);
            posix_spawn_file_actions_destroy(&actions);
        }
        ::close(fds[1]);
        if (error) {
            ::close(fds[0]);
            throw std::runtime_error("cannot launch readFilesCommand: "+std::string(std::strerror(error)));
        }
        pipe_=fds[0];
    }
    ~Lines() { if (gzip_) gzclose(gzip_); reap(true); }
    bool line(std::string& out) {
        out.clear();
        for (;;) {
            if (begin_==end_ && !refill()) {
                if (out.empty()) return false;
                break;
            }
            const auto p=buffer_.data()+begin_;
            const auto newline=static_cast<const char*>(std::memchr(p,'\n',end_-begin_));
            if (newline) {
                out.append(p,newline-p);
                begin_=newline-buffer_.data()+1;
                break;
            }
            out.append(p,end_-begin_);
            begin_=end_;
        }
        if (!out.empty() && out.back()=='\r') out.pop_back();
        return true;
    }
};

} // namespace krinon::star2711b
